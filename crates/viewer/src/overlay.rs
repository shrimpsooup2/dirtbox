//! Map overlays: what each cell's colour means, and the legend that explains it.
//!
//! Colour follows the job it does:
//! - magnitudes use a single blue hue, dark (low) to light (high), so low
//!   values recede into the dark background;
//! - signed quantities use blue ↔ red around a neutral grey midpoint;
//! - climate zones use a handful of categorical hues, always with their name
//!   in the legend and on hover.
//!
//! The "Satellite" view isn't a data encoding: it approximates what the
//! planet looks like from orbit (bare ground, water, ice and clouds).

use dirtbox_chemistry::{Genome, Habitat, Module, pool};
use dirtbox_climate::ClimateZone;
use dirtbox_core::Vec3;
use dirtbox_geology::Boundary;
use dirtbox_geology::rock::{BASALT, CARBONATE, Column, GRANITE, SEDIMENT};
use dirtbox_grid::GeodesicGrid;
use dirtbox_organism::{BARE, GrowthForm};
use dirtbox_sim::WorldState;

pub type Rgb = [u8; 3];

/// Single-hue blue ramp, darkest to lightest (steps 700 → 100).
const SEQUENTIAL: [u32; 13] = [
    0x0d366b, 0x104281, 0x184f95, 0x1c5cab, 0x256abf, 0x2a78d6, 0x3987e5, 0x5598e7, 0x6da7ec,
    0x86b6ef, 0x9ec5f4, 0xb7d3f6, 0xcde2fb,
];
const DIVERGING_NEGATIVE: u32 = 0x6da7ec;
const DIVERGING_MIDPOINT: u32 = 0x383835;
const DIVERGING_POSITIVE: u32 = 0xe66767;
const PLAIN: u32 = 0x77776f;
/// Non-data surface tones for the zone map.
const ZONE_OCEAN: u32 = 0x2b3440;
const ZONE_SEA_ICE: u32 = 0x9aa3ad;
const ZONE_ICE_CAP: u32 = 0xe6eaee;

fn hex(c: u32) -> Rgb {
    [(c >> 16) as u8, (c >> 8) as u8, c as u8]
}

fn lerp(a: Rgb, b: Rgb, t: f32) -> Rgb {
    std::array::from_fn(|i| {
        (a[i] as f32 + (b[i] as f32 - a[i] as f32) * t.clamp(0.0, 1.0)).round() as u8
    })
}

/// Sequential colour for t in [0, 1].
pub fn sequential(t: f32) -> Rgb {
    let x = t.clamp(0.0, 1.0) * (SEQUENTIAL.len() - 1) as f32;
    let i = (x as usize).min(SEQUENTIAL.len() - 2);
    lerp(hex(SEQUENTIAL[i]), hex(SEQUENTIAL[i + 1]), x - i as f32)
}

/// Diverging colour for t in [−1, 1]; equal-length arms around grey.
pub fn diverging(t: f32) -> Rgb {
    let t = t.clamp(-1.0, 1.0);
    if t < 0.0 {
        lerp(hex(DIVERGING_MIDPOINT), hex(DIVERGING_NEGATIVE), -t)
    } else {
        lerp(hex(DIVERGING_MIDPOINT), hex(DIVERGING_POSITIVE), t)
    }
}

/// The five main climate groups shown on the zone map.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZoneGroup {
    Tropical,
    Arid,
    Temperate,
    Continental,
    Tundra,
}

impl ZoneGroup {
    pub const ALL: [ZoneGroup; 5] = [
        ZoneGroup::Tropical,
        ZoneGroup::Arid,
        ZoneGroup::Temperate,
        ZoneGroup::Continental,
        ZoneGroup::Tundra,
    ];

    pub fn label(self) -> &'static str {
        match self {
            ZoneGroup::Tropical => "Tropical",
            ZoneGroup::Arid => "Arid",
            ZoneGroup::Temperate => "Temperate",
            ZoneGroup::Continental => "Continental",
            ZoneGroup::Tundra => "Tundra",
        }
    }

    /// Hues from the categorical palette (dark-surface steps), chosen to echo
    /// familiar map conventions: green tropics, yellow deserts.
    pub fn colour(self) -> Rgb {
        hex(match self {
            ZoneGroup::Tropical => 0x199e70,
            ZoneGroup::Arid => 0xc98500,
            ZoneGroup::Temperate => 0x3987e5,
            ZoneGroup::Continental => 0x9085e9,
            ZoneGroup::Tundra => 0xd55181,
        })
    }

    fn of(zone: ClimateZone) -> Option<ZoneGroup> {
        Some(match zone {
            ClimateZone::Rainforest | ClimateZone::Monsoon | ClimateZone::Savanna => {
                ZoneGroup::Tropical
            }
            ClimateZone::Desert | ClimateZone::Steppe => ZoneGroup::Arid,
            ClimateZone::Temperate => ZoneGroup::Temperate,
            ClimateZone::Continental => ZoneGroup::Continental,
            ClimateZone::Tundra => ZoneGroup::Tundra,
            ClimateZone::Ocean | ClimateZone::SeaIce | ClimateZone::IceCap => return None,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Overlay {
    Satellite,
    Elevation,
    Temperature,
    Precipitation,
    AnnualPrecipitation,
    Wind,
    Clouds,
    SnowIce,
    Rivers,
    ClimateZones,
    Sunlight,
    Latitude,
    CellArea,
    Plain,
    Biomass,
    Metabolism,
    Diversity,
    Oxygen,
    LakeOxygen,
    Organics,
    Nutrients,
    Methane,
    Peat,
    LeafCover,
    CanopyHeight,
    GrowthForms,
    LeafColour,
    Animals,
    Plates,
    CrustAge,
    Rock,
    CrustThickness,
    HeatFlow,
    Volcanoes,
    Erosion,
    SurfaceWater,
    Groundwater,
    Salinity,
    FrozenGround,
    Tides,
}

/// Rocks lying at the surface, for the rock map: names and colours, in the
/// order of `dirtbox_geology::rock::Rock`.
pub const ROCKS: [(&str, u32); 4] = [
    ("Granite", 0xd55181),
    ("Basalt", 0x3987e5),
    ("Sediment", 0xc98500),
    ("Limestone", 0x199e70),
];

/// Kinds of frozen ground: names and colours.
const FROZEN: [(&str, u32); 3] = [
    ("Glaciers and ice sheets", 0xe6eaee),
    ("Permafrost", 0x9085e9),
    ("Frozen for now", 0x3987e5),
];

/// What plates do at their edges: names and colours.
const EDGES: [(&str, u32); 4] = [
    ("Pulling apart (ridges, rifts)", 0xe66767),
    ("Sinking (trenches, arcs)", 0x3987e5),
    ("Continents colliding", 0xe0a526),
    ("Sliding past", 0x199e70),
];

/// Quiet tones that tell neighbouring plates apart without competing with
/// the colours of their edges.
const PLATE_TONES: [u32; 6] = [0x3a3f47, 0x5b6068, 0x4a4640, 0x6b665d, 0x465048, 0x5d5364];

fn edge_kind(b: Boundary) -> Option<usize> {
    match b {
        Boundary::None => None,
        Boundary::Divergent => Some(0),
        Boundary::Trench | Boundary::Overriding => Some(1),
        Boundary::Collision => Some(2),
        Boundary::Transform => Some(3),
    }
}

/// The rock lying at the surface of a crustal column: whatever covers it
/// more than thinly.
pub fn surface_rock(column: &Column) -> usize {
    let cover = column.thickness_of(SEDIMENT) + column.thickness_of(CARBONATE);
    if cover > 300.0 {
        if column.thickness_of(CARBONATE) > column.thickness_of(SEDIMENT) {
            CARBONATE
        } else {
            SEDIMENT
        }
    } else if column.is_continental() {
        GRANITE
    } else {
        BASALT
    }
}

/// What a strain mainly lives on, for the metabolism map.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lifestyle {
    Fermenter,
    Methanogen,
    Chemosynthesiser,
    AnoxygenicPhototroph,
    OxygenicPhototroph,
    AerobicHeterotroph,
    Predator,
}

impl Lifestyle {
    pub const ALL: [Lifestyle; 7] = [
        Lifestyle::Fermenter,
        Lifestyle::Methanogen,
        Lifestyle::Chemosynthesiser,
        Lifestyle::AnoxygenicPhototroph,
        Lifestyle::OxygenicPhototroph,
        Lifestyle::AerobicHeterotroph,
        Lifestyle::Predator,
    ];

    /// The module a genome runs best (nitrogen fixation aside).
    pub fn of(g: &Genome) -> Lifestyle {
        let main = Module::ALL
            .iter()
            .filter(|&&m| m != Module::NitrogenFixation)
            .max_by(|&&a, &&b| g.efficiency(a).total_cmp(&g.efficiency(b)))
            .copied()
            .unwrap_or(Module::Fermentation);
        match main {
            Module::Fermentation | Module::NitrogenFixation => Lifestyle::Fermenter,
            Module::Methanogenesis => Lifestyle::Methanogen,
            Module::Chemosynthesis => Lifestyle::Chemosynthesiser,
            Module::AnoxygenicPhotosynthesis => Lifestyle::AnoxygenicPhototroph,
            Module::OxygenicPhotosynthesis => Lifestyle::OxygenicPhototroph,
            Module::AerobicRespiration => Lifestyle::AerobicHeterotroph,
            Module::Phagocytosis => Lifestyle::Predator,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Lifestyle::Fermenter => "Fermenters",
            Lifestyle::Methanogen => "Methanogens",
            Lifestyle::Chemosynthesiser => "Chemosynthesisers",
            Lifestyle::AnoxygenicPhototroph => "Purple phototrophs (no O₂)",
            Lifestyle::OxygenicPhototroph => "Oxygenic phototrophs",
            Lifestyle::AerobicHeterotroph => "Aerobic decomposers",
            Lifestyle::Predator => "Predators",
        }
    }

    /// Categorical hues: green for the oxygen makers, violet for the
    /// purple bacteria, amber for the fermenters.
    pub fn colour(self) -> Rgb {
        hex(match self {
            Lifestyle::Fermenter => 0xc98500,
            Lifestyle::Methanogen => 0xd55181,
            Lifestyle::Chemosynthesiser => 0x3987e5,
            Lifestyle::AnoxygenicPhototroph => 0x9085e9,
            Lifestyle::OxygenicPhototroph => 0x199e70,
            Lifestyle::AerobicHeterotroph => 0xe66767,
            Lifestyle::Predator => 0xe6eaee,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scale {
    None,
    Sequential,
    Diverging,
    Categorical,
}

pub struct Legend {
    pub scale: Scale,
    pub low: String,
    pub mid: Option<String>,
    pub high: String,
    pub note: &'static str,
    /// Names and colours, for categorical maps.
    pub categories: Vec<(&'static str, Rgb)>,
}

impl Legend {
    pub fn none(note: &'static str) -> Self {
        Legend {
            scale: Scale::None,
            low: String::new(),
            mid: None,
            high: String::new(),
            note,
            categories: Vec::new(),
        }
    }

    fn sequential(low: impl Into<String>, high: impl Into<String>, note: &'static str) -> Self {
        Legend {
            scale: Scale::Sequential,
            low: low.into(),
            mid: None,
            high: high.into(),
            note,
            categories: Vec::new(),
        }
    }

    fn categorical(categories: Vec<(&'static str, Rgb)>, note: &'static str) -> Self {
        Legend {
            scale: Scale::Categorical,
            low: String::new(),
            mid: None,
            high: String::new(),
            note,
            categories,
        }
    }
}

impl Overlay {
    pub const ALL: [Overlay; 40] = [
        Overlay::Satellite,
        Overlay::Elevation,
        Overlay::Temperature,
        Overlay::Precipitation,
        Overlay::AnnualPrecipitation,
        Overlay::Wind,
        Overlay::Clouds,
        Overlay::SnowIce,
        Overlay::Rivers,
        Overlay::SurfaceWater,
        Overlay::Groundwater,
        Overlay::Salinity,
        Overlay::FrozenGround,
        Overlay::Tides,
        Overlay::ClimateZones,
        Overlay::Sunlight,
        Overlay::Latitude,
        Overlay::LeafCover,
        Overlay::CanopyHeight,
        Overlay::GrowthForms,
        Overlay::LeafColour,
        Overlay::Peat,
        Overlay::Animals,
        Overlay::Biomass,
        Overlay::Metabolism,
        Overlay::Diversity,
        Overlay::Methane,
        Overlay::Oxygen,
        Overlay::LakeOxygen,
        Overlay::Organics,
        Overlay::Nutrients,
        Overlay::Plates,
        Overlay::CrustAge,
        Overlay::Rock,
        Overlay::CrustThickness,
        Overlay::HeatFlow,
        Overlay::Volcanoes,
        Overlay::Erosion,
        Overlay::CellArea,
        Overlay::Plain,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Overlay::Satellite => "Satellite",
            Overlay::Elevation => "Elevation",
            Overlay::Temperature => "Temperature",
            Overlay::Precipitation => "Rain and snow (now)",
            Overlay::AnnualPrecipitation => "Rain and snow (yearly)",
            Overlay::Wind => "Wind speed",
            Overlay::Clouds => "Cloud cover",
            Overlay::SnowIce => "Snow and ice",
            Overlay::Rivers => "Rivers",
            Overlay::SurfaceWater => "Lakes and wetlands",
            Overlay::Groundwater => "Groundwater depth",
            Overlay::Salinity => "Salinity",
            Overlay::FrozenGround => "Glaciers and permafrost",
            Overlay::Tides => "Tides",
            Overlay::ClimateZones => "Climate zones",
            Overlay::Sunlight => "Sunlight",
            Overlay::Latitude => "Latitude",
            Overlay::CellArea => "Cell area",
            Overlay::Plain => "Plain",
            Overlay::LeafCover => "Plants: leaf cover",
            Overlay::CanopyHeight => "Plants: canopy height",
            Overlay::GrowthForms => "Plants: growth form",
            Overlay::LeafColour => "Plants: leaf colour",
            Overlay::Animals => "Animals: density",
            Overlay::Biomass => "Microbes: biomass",
            Overlay::Metabolism => "Microbes: main metabolism",
            Overlay::Diversity => "Microbes: diversity",
            Overlay::Oxygen => "Water: dissolved oxygen",
            Overlay::LakeOxygen => "Water: oxygen deep in lakes",
            Overlay::Methane => "Microbes: methane",
            Overlay::Peat => "Plants: peat",
            Overlay::Organics => "Water: organic food",
            Overlay::Nutrients => "Water: nutrients",
            Overlay::Plates => "Geology: plates",
            Overlay::CrustAge => "Geology: age of the crust",
            Overlay::Rock => "Geology: rock",
            Overlay::CrustThickness => "Geology: crust thickness",
            Overlay::HeatFlow => "Geology: heat flow",
            Overlay::Volcanoes => "Geology: volcanoes",
            Overlay::Erosion => "Geology: erosion",
        }
    }

    /// Whether colours change as the simulation runs.
    pub fn is_live(self) -> bool {
        !matches!(self, Overlay::Latitude | Overlay::CellArea | Overlay::Plain)
    }

    /// Whether the map shows the geology, which noise worlds lack.
    pub fn is_geology(self) -> bool {
        matches!(
            self,
            Overlay::Plates
                | Overlay::CrustAge
                | Overlay::Rock
                | Overlay::CrustThickness
                | Overlay::HeatFlow
                | Overlay::Volcanoes
        )
    }

    /// Raw value per cell (in the overlay's display unit).
    pub fn values(self, state: &WorldState, radius_km: f64) -> Vec<f32> {
        let grid = &state.grid;
        let c = &state.climate;
        let t = &state.terrain;
        let year = c.stats.last_year.as_ref();
        let life = &state.life;
        let veg = &state.vegetation;
        let geology = state.geology.as_ref();
        let crust = |cell: u32| geology.and_then(|g| g.parcel_at(cell));
        let air_oxygen = state.planet().atmosphere.o2 / 0.21;
        let saturated = 0.25 * life.params.mixed_layer;
        // Animals per km² of the real planet: each one on the living surface
        // stands for 1/s² of them.
        let mut animals = vec![0.0; grid.cell_count()];
        let s2 = state.animals.living_scale().powi(2);
        if s2 > 0.0 {
            let geo = c.geometry();
            for a in state.animals.animals() {
                animals[a.cell as usize] += 1e6 / (geo.area[a.cell as usize] * s2);
            }
        }
        grid.cells()
            .map(|cell| {
                let i = cell as usize;
                (match self {
                    Overlay::Satellite | Overlay::Plain | Overlay::ClimateZones => 0.0,
                    Overlay::Elevation => t.height_above_sea(cell),
                    Overlay::Temperature => c.temperature[i] - 273.15,
                    Overlay::Precipitation => c.precipitation[i] * 86_400.0,
                    Overlay::AnnualPrecipitation => {
                        year.map_or(f64::NAN, |y| y.annual_precipitation(i))
                    }
                    Overlay::Wind => c.wind[i].length(),
                    Overlay::Clouds => c.cloud[i] * 100.0,
                    Overlay::SnowIce => {
                        if t.is_ocean(cell) {
                            c.sea_ice[i]
                        } else {
                            c.snow(i) / 1000.0
                        }
                    }
                    Overlay::Rivers => c.land.discharge[i],
                    Overlay::SurfaceWater => 100.0 * (c.land.lake_share[i] + c.land.wetland[i]),
                    Overlay::Groundwater => c.land.water_table[i],
                    Overlay::Salinity => 1e3 * c.salinity(t, i),
                    // An entry of `FROZEN`, or −1.
                    Overlay::FrozenGround => {
                        if t.is_ocean(cell) {
                            -1.0
                        } else if c.glaciers.share(i) > 0.1 {
                            0.0
                        } else if c.land.permafrost(i) {
                            1.0
                        } else if c.land.frost[i] > 0.0 {
                            2.0
                        } else {
                            -1.0
                        }
                    }
                    Overlay::Tides => c.coasts.range[i],
                    Overlay::Sunlight => c.insolation[i],
                    Overlay::Latitude => grid.latitude(cell).to_degrees(),
                    Overlay::CellArea => grid.area(cell) * radius_km * radius_km,
                    Overlay::LeafCover => veg.leaf_area()[i],
                    Overlay::CanopyHeight => veg.canopy_height(cell),
                    Overlay::GrowthForms if veg.leaf_area()[i] < BARE && !t.is_ocean(cell) => -1.0,
                    Overlay::GrowthForms => veg.dominant(cell).map_or(-1.0, |c| {
                        let g = &veg.lineage(c.lineage).unwrap().genome;
                        GrowthForm::ALL.iter().position(|&f| f == g.form()).unwrap() as f64
                    }),
                    Overlay::Animals => animals[i],
                    Overlay::LeafColour => veg.dominant(cell).map_or(-1.0, |c| {
                        veg.lineage(c.lineage).unwrap().genome.pigment as f64
                    }),
                    // g C per m².
                    Overlay::Biomass => life.biomass(cell) * 12.0,
                    Overlay::Metabolism => life.dominant(cell).map_or(-1.0, |id| {
                        let g = &life.registry().get(id).unwrap().genome;
                        Lifestyle::ALL
                            .iter()
                            .position(|&l| l == Lifestyle::of(g))
                            .unwrap() as f64
                    }),
                    Overlay::Diversity => life.diversity(cell),
                    // Percent of saturation with today's air.
                    Overlay::Oxygen => {
                        100.0
                            * if t.is_ocean(cell) {
                                life.pool(cell, pool::O2) / saturated
                            } else {
                                air_oxygen
                            }
                    }
                    // mg per litre at the bottom of lakes, or NaN without any.
                    Overlay::LakeOxygen => lake_oxygen(state, cell).map_or(f64::NAN, |o| o.1),
                    // g CH₄ per m² and year.
                    Overlay::Methane => life.methane(cell) * 16.0,
                    // kg C per m².
                    Overlay::Peat => veg.dead(cell).peat * 0.012,
                    Overlay::Organics => life.pool(cell, pool::ORGANICS),
                    // The scarcer of N and P, as P-equivalents (N/16).
                    Overlay::Nutrients => (life.pool(cell, pool::NITROGEN) / 16.0)
                        .min(life.pool(cell, pool::PHOSPHORUS)),
                    // The kind of boundary, or −1 inside a plate.
                    Overlay::Plates => geology
                        .and_then(|g| edge_kind(g.map.boundary[i]))
                        .map_or(-1.0, |k| k as f64),
                    // Myr; continents have none that means much.
                    Overlay::CrustAge => crust(cell)
                        .filter(|p| !p.column.is_continental())
                        .map_or(-1.0, |_| geology.unwrap().age_at(cell)),
                    Overlay::Rock => crust(cell).map_or(-1.0, |p| surface_rock(&p.column) as f64),
                    Overlay::CrustThickness => {
                        crust(cell).map_or(f64::NAN, |p| p.column.thickness() / 1e3)
                    }
                    Overlay::HeatFlow => geology.map_or(f64::NAN, |g| g.map.heat_flow[i] * 1e3),
                    // Metres per million years.
                    Overlay::Volcanoes => geology.map_or(f64::NAN, |g| g.map.volcanism[i] * 1e6),
                    Overlay::Erosion => t.erosion[i] * 1e6,
                }) as f32
            })
            .collect()
    }

    /// Colour per cell and the legend describing it.
    pub fn colours(self, state: &WorldState, values: &[f32]) -> (Vec<Rgb>, Legend) {
        let terrain = &state.terrain;
        let n = values.len();
        let ocean = terrain.ocean_mask();
        if self.is_geology() && state.geology.is_none() {
            return (
                vec![hex(PLAIN); n],
                Legend::none(
                    "This world's landscape came from noise. Start plate tectonics in the Geology tab.",
                ),
            );
        }
        match self {
            Overlay::Plates => {
                let tone = plate_tones(state);
                (
                    (0..n)
                        .map(|i| {
                            if values[i] >= 0.0 {
                                hex(EDGES[values[i] as usize].1)
                            } else {
                                // Continents stand out a little.
                                let g = state.geology.as_ref().unwrap();
                                let land = g
                                    .parcel_at(i as u32)
                                    .is_some_and(|p| p.column.is_continental());
                                lerp(tone[i], hex(0xffffff), if land { 0.22 } else { 0.0 })
                            }
                        })
                        .collect(),
                    Legend::categorical(
                        EDGES.iter().map(|&(name, c)| (name, hex(c))).collect(),
                        "Grey tones are plates, lighter where they carry continents. Arrows show where they are going.",
                    ),
                )
            }
            Overlay::CrustAge => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.0 {
                            hex(PLAIN)
                        } else {
                            // Young floor light, old floor dark.
                            sequential(1.0 - values[i] / 200.0)
                        }
                    })
                    .collect(),
                Legend {
                    scale: Scale::Sequential,
                    low: "200+ Myr".into(),
                    mid: None,
                    high: "new".into(),
                    note: "Time since ocean floor formed at a ridge. Continents, far older, are grey.",
                    categories: Vec::new(),
                },
            ),
            Overlay::Rock => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.0 {
                            hex(PLAIN)
                        } else {
                            let c = hex(ROCKS[values[i] as usize].1);
                            // The sea floor is darker, so coasts show.
                            if ocean[i] {
                                lerp(c, hex(0x101418), 0.45)
                            } else {
                                c
                            }
                        }
                    })
                    .collect(),
                Legend::categorical(
                    ROCKS.iter().map(|&(name, c)| (name, hex(c))).collect(),
                    "What lies at the surface; darker under the sea. Basalt and limestone weather fastest.",
                ),
            ),
            Overlay::CrustThickness => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 5.0, 70.0)))
                    .collect(),
                Legend::sequential(
                    "5 km",
                    "70 km",
                    "Thick, light crust floats high: continents and mountain ranges. Logarithmic.",
                ),
            ),
            Overlay::HeatFlow => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 25.0, 400.0)))
                    .collect(),
                Legend::sequential(
                    "25 mW/m²",
                    "400 mW/m²",
                    "Heat rising through the ground: most at young ocean ridges, least through old continents. Logarithmic.",
                ),
            ),
            Overlay::Volcanoes => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.1 {
                            empty(ocean[i])
                        } else {
                            sequential(log_scale(values[i], 0.1, 1_000.0).max(0.04))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "0.1 m/Myr",
                    "1,000 m/Myr",
                    "Lava and magma added to the crust: ridges, arcs over trenches, and hotspots. Logarithmic.",
                ),
            ),
            Overlay::Erosion => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else {
                            sequential(log_scale(values[i], 1.0, 2_000.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "1 m/Myr",
                    "2,000 m/Myr",
                    "How fast rivers wear the land down. Fresh rock feeds soils and draws CO₂ from the air. Logarithmic.",
                ),
            ),
            Overlay::Satellite => (
                (0..n).map(|i| satellite(state, i)).collect(),
                Legend::none(if state.vegetation.is_alive() {
                    "How the planet would look from orbit. Plants green the land, darkest where forests stand; dense microbes tint the water."
                } else if state.life.is_alive() {
                    "How the planet would look from orbit. Dense microbial life tints the water green and darkens the land."
                } else {
                    "How the planet would look from orbit. No life yet, so the land is bare rock, sand and soil."
                }),
            ),
            Overlay::Plain => (vec![hex(PLAIN); n], Legend::none("The bare grid.")),
            Overlay::Elevation => {
                let max_land = values.iter().copied().fold(1.0f32, f32::max);
                let max_depth = values.iter().copied().fold(-1.0f32, f32::min).abs();
                (
                    values
                        .iter()
                        .map(|&h| elevation_colour(h, max_land, max_depth))
                        .collect(),
                    Legend {
                        scale: Scale::Diverging,
                        low: format!("{} m deep", group(max_depth)),
                        mid: Some("sea level".into()),
                        high: format!("{} m high", group(max_land)),
                        note: "Below sea level in blue, land in red.",
                        categories: Vec::new(),
                    },
                )
            }
            Overlay::Temperature => (
                values.iter().map(|&c| diverging(c / 40.0)).collect(),
                Legend {
                    scale: Scale::Diverging,
                    low: "−40 °C".into(),
                    mid: Some("0 °C".into()),
                    high: "+40 °C".into(),
                    note: "",
                    categories: Vec::new(),
                },
            ),
            Overlay::Precipitation => (
                values
                    .iter()
                    .map(|&p| sequential(log_scale(p, 0.1, 30.0)))
                    .collect(),
                Legend::sequential("0.1 mm/day", "30 mm/day", "Logarithmic scale."),
            ),
            Overlay::AnnualPrecipitation => {
                if values.iter().all(|v| v.is_nan()) {
                    (
                        vec![hex(PLAIN); n],
                        Legend::none(
                            "Appears after the first full planet year has been simulated.",
                        ),
                    )
                } else {
                    (
                        values
                            .iter()
                            .map(|&p| sequential(log_scale(p, 50.0, 4000.0)))
                            .collect(),
                        Legend::sequential(
                            "50 mm/yr",
                            "4,000 mm/yr",
                            "Logarithmic scale, over the last full planet year.",
                        ),
                    )
                }
            }
            Overlay::Wind => (
                values.iter().map(|&v| sequential(v / 15.0)).collect(),
                Legend::sequential(
                    "0 m/s",
                    "15 m/s",
                    "Surface wind. Arrows show direction when zoomed in.",
                ),
            ),
            Overlay::Clouds => (
                values.iter().map(|&v| sequential(v / 100.0)).collect(),
                Legend::sequential("clear", "overcast", ""),
            ),
            Overlay::SnowIce => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 0.01, 5.0)))
                    .collect(),
                Legend::sequential(
                    "1 cm",
                    "5 m",
                    "Sea ice thickness over water, snow (water equivalent) on land.",
                ),
            ),
            Overlay::Rivers => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else {
                            sequential(log_scale(values[i], 10.0, 100_000.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "10 m³/s",
                    "100,000 m³/s",
                    "River discharge on land, logarithmic.",
                ),
            ),
            Overlay::SurfaceWater => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else {
                            sequential(log_scale(values[i], 0.5, 100.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "0.5%",
                    "100%",
                    "Share of the land under lakes, bogs and marshes. Logarithmic.",
                ),
            ),
            Overlay::Groundwater => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else {
                            // Shallow is light, like the wetlands it feeds.
                            sequential(1.0 - log_scale(values[i], 0.3, 100.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "100 m down",
                    "30 cm down",
                    "Depth from the ground to the water table. Logarithmic.",
                ),
            ),
            Overlay::Salinity => (
                values
                    .iter()
                    .map(|&s| {
                        // Around Earth's sea, stretched there so that the
                        // small differences between seas show.
                        let off = (s.max(1e-3) / 35.0).ln() / 100f32.ln();
                        diverging(off.signum() * off.abs().min(1.0).sqrt())
                    })
                    .collect(),
                Legend {
                    scale: Scale::Diverging,
                    low: "fresh".into(),
                    mid: Some("35 g/kg".into()),
                    high: "brine".into(),
                    note: "Salt in the sea's surface, in lakes, and elsewhere in streams. Grey is as salty as Earth's sea.",
                    categories: Vec::new(),
                },
            ),
            Overlay::FrozenGround => (
                (0..n)
                    .map(|i| {
                        if values[i] >= 0.0 {
                            hex(FROZEN[values[i] as usize].1)
                        } else {
                            empty(ocean[i])
                        }
                    })
                    .collect(),
                Legend::categorical(
                    FROZEN.iter().map(|&(name, c)| (name, hex(c))).collect(),
                    "Ground that stays frozen all year holds up the water, so its summers are boggy.",
                ),
            ),
            Overlay::Tides => (
                (0..n)
                    .map(|i| {
                        if values[i] > 0.0 {
                            sequential(log_scale(values[i], 0.1, 10.0))
                        } else {
                            empty(ocean[i])
                        }
                    })
                    .collect(),
                if values.iter().any(|&v| v > 0.0) {
                    Legend::sequential(
                        "10 cm",
                        "10 m",
                        "Height between low and high water at spring tides. Logarithmic. Wide shelves and bays raise it.",
                    )
                } else {
                    Legend::none(
                        "This world has no tides: nothing moves across its sky to pull at the sea. Add a moon in the Planet tab.",
                    )
                },
            ),
            Overlay::ClimateZones => match state.climate.stats.last_year.as_ref() {
                None => (
                    vec![hex(PLAIN); n],
                    Legend::none("Appears after the first full planet year has been simulated."),
                ),
                Some(year) => (
                    year.zones
                        .iter()
                        .map(|&z| match z {
                            ClimateZone::Ocean => hex(ZONE_OCEAN),
                            ClimateZone::SeaIce => hex(ZONE_SEA_ICE),
                            ClimateZone::IceCap => hex(ZONE_ICE_CAP),
                            other => ZoneGroup::of(other).map_or(hex(PLAIN), ZoneGroup::colour),
                        })
                        .collect(),
                    Legend::categorical(
                        ZoneGroup::ALL
                            .iter()
                            .map(|g| (g.label(), g.colour()))
                            .collect(),
                        "Köppen groups, diagnosed from the last simulated year. Hover a cell for its exact zone.",
                    ),
                ),
            },
            Overlay::LeafCover => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else if values[i] <= 0.01 {
                            empty(false)
                        } else {
                            sequential((values[i] / 6.0).sqrt().max(0.04))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "bare",
                    "LAI 6",
                    "Leaf area index: square metres of leaves over each square metre of ground.",
                ),
            ),
            Overlay::CanopyHeight => (
                (0..n)
                    .map(|i| {
                        if ocean[i] {
                            hex(ZONE_OCEAN)
                        } else if values[i] <= 0.0 {
                            empty(false)
                        } else {
                            sequential(log_scale(values[i], 0.01, 40.0).max(0.04))
                        }
                    })
                    .collect(),
                Legend::sequential("1 cm", "40 m", "Height of the canopy, logarithmic."),
            ),
            Overlay::Animals => (
                (0..n)
                    .map(|i| {
                        if values[i] <= 0.0 {
                            empty(ocean[i])
                        } else {
                            sequential(log_scale(values[i], 1.0, 1e7).max(0.04))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "1/km²",
                    "10⁷/km²",
                    "Animals per square kilometre, logarithmic: each one on the living surface stands for many on the real planet.",
                ),
            ),
            Overlay::GrowthForms => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.0 {
                            empty(ocean[i])
                        } else {
                            growth_form_colour(GrowthForm::ALL[values[i] as usize])
                        }
                    })
                    .collect(),
                Legend::categorical(
                    GrowthForm::ALL
                        .iter()
                        .map(|&f| (f.label(), growth_form_colour(f)))
                        .collect(),
                    "The growth form holding the most plant carbon in each cell.",
                ),
            ),
            Overlay::LeafColour => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.0 {
                            empty(ocean[i])
                        } else {
                            leaf_colour(values[i] as f64, 0.8)
                        }
                    })
                    .collect(),
                Legend::none(
                    "The colour of the main plants' leaves: the light their pigments don't absorb. Earth's plants absorb blue and red and look green; under a red star they shift to catch redder light.",
                ),
            ),
            Overlay::Biomass => (
                (0..n)
                    .map(|i| {
                        if values[i] <= 0.0 {
                            empty(ocean[i])
                        } else {
                            sequential(log_scale(values[i], 1e-4, 10.0).max(0.04))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "0.0001 g C/m²",
                    "10 g C/m²",
                    "Living microbes, logarithmic. Uncoloured cells are lifeless.",
                ),
            ),
            Overlay::Metabolism => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.0 {
                            empty(ocean[i])
                        } else {
                            Lifestyle::ALL[values[i] as usize].colour()
                        }
                    })
                    .collect(),
                Legend::categorical(
                    Lifestyle::ALL
                        .iter()
                        .map(|l| (l.label(), l.colour()))
                        .collect(),
                    "How the most abundant strain in each cell makes its living.",
                ),
            ),
            Overlay::Diversity => (
                (0..n)
                    .map(|i| {
                        if values[i] <= 0.0 {
                            empty(ocean[i])
                        } else {
                            sequential((values[i] - 1.0) / 5.0)
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "1 strain",
                    "6+ strains",
                    "Effective number of strains (Shannon diversity).",
                ),
            ),
            Overlay::Oxygen => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 0.001, 100.0)))
                    .collect(),
                Legend::sequential(
                    "0.001%",
                    "100%",
                    "Dissolved O₂ as a share of water saturated with today's air (land: the air). Logarithmic.",
                ),
            ),
            Overlay::LakeOxygen => (
                (0..n)
                    .map(|i| {
                        if values[i].is_nan() {
                            empty(ocean[i])
                        } else {
                            sequential(values[i] / 14.0)
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "0 mg/L",
                    "14 mg/L",
                    "Oxygen in the deepest layer of lakes. Few fish live below 2 mg/L. Grey land has no lakes.",
                ),
            ),
            Overlay::Methane => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.001 {
                            empty(ocean[i])
                        } else {
                            sequential(log_scale(values[i], 0.001, 10.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "0.001 g/m²",
                    "10 g/m²",
                    "Methane that microbes gave off over the last year, most of it from bogs and marshes. Logarithmic.",
                ),
            ),
            Overlay::Peat => (
                (0..n)
                    .map(|i| {
                        if values[i] < 0.001 {
                            empty(ocean[i])
                        } else {
                            sequential(log_scale(values[i], 0.001, 100.0))
                        }
                    })
                    .collect(),
                Legend::sequential(
                    "1 g C/m²",
                    "100 kg C/m²",
                    "Carbon in peat, the dead plants that cold wet ground keeps. Logarithmic.",
                ),
            ),
            Overlay::Organics => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 1e-4, 10.0)))
                    .collect(),
                Legend::sequential(
                    "0.0001 mol C/m²",
                    "10 mol C/m²",
                    "Dissolved and dead organic matter: food for fermenters and decomposers. Logarithmic.",
                ),
            ),
            Overlay::Nutrients => (
                values
                    .iter()
                    .map(|&v| sequential(log_scale(v, 1e-5, 0.3)))
                    .collect(),
                Legend::sequential(
                    "0.00001 mol/m²",
                    "0.3 mol/m²",
                    "Whichever of nitrogen and phosphorus is scarcer for growth (as phosphate-equivalents). Logarithmic.",
                ),
            ),
            Overlay::Sunlight => (
                values.iter().map(|&v| sequential(v / 550.0)).collect(),
                Legend::sequential(
                    "0 W/m²",
                    "550 W/m²",
                    "Sunlight at the top of the atmosphere right now.",
                ),
            ),
            Overlay::Latitude => (
                values.iter().map(|&lat| diverging(lat / 90.0)).collect(),
                Legend {
                    scale: Scale::Diverging,
                    low: "90° S".into(),
                    mid: Some("Equator".into()),
                    high: "90° N".into(),
                    note: "",
                    categories: Vec::new(),
                },
            ),
            Overlay::CellArea => {
                let (lo, hi) = values
                    .iter()
                    .fold((f32::MAX, f32::MIN), |(lo, hi), &v| (lo.min(v), hi.max(v)));
                let span = (hi - lo).max(f32::EPSILON);
                (
                    values
                        .iter()
                        .map(|&v| sequential((v - lo) / span))
                        .collect(),
                    Legend::sequential(
                        format!("{} km²", group(lo)),
                        format!("{} km²", group(hi)),
                        "The smallest cells are the 12 pentagons.",
                    ),
                )
            }
        }
    }
}

/// A tone for every cell such that plates that touch differ where they can:
/// each plate, largest first, takes the tone its neighbours use least.
fn plate_tones(state: &WorldState) -> Vec<Rgb> {
    let Some(g) = &state.geology else {
        return Vec::new();
    };
    let plates = g.plates.len();
    let mut touching = vec![std::collections::BTreeSet::new(); plates];
    let on = |c: u32| g.map.plate[c as usize] as usize;
    for c in state.grid.cells() {
        for &nb in state.grid.neighbours(c) {
            let (p, q) = (on(c), on(nb));
            if p != q && p < plates && q < plates {
                touching[p].insert(q);
            }
        }
    }
    let mut order: Vec<usize> = (0..plates).collect();
    order.sort_by(|&a, &b| {
        g.plates[b]
            .area
            .total_cmp(&g.plates[a].area)
            .then(a.cmp(&b))
    });
    let mut tone = vec![usize::MAX; plates];
    for p in order {
        // Start from the plate's own number, so tones stay put over time.
        let first = g.plates[p].id as usize;
        tone[p] = (0..PLATE_TONES.len())
            .map(|k| (first + k) % PLATE_TONES.len())
            .min_by_key(|&t| touching[p].iter().filter(|&&q| tone[q] == t).count())
            .unwrap();
    }
    state
        .grid
        .cells()
        .map(|c| tone.get(on(c)).map_or(hex(PLAIN), |&t| hex(PLATE_TONES[t])))
        .collect()
}

/// Depth in the blue arm, height in the red arm; square-root scaled so
/// shallow seas and lowlands still separate.
fn elevation_colour(h: f32, max_land: f32, max_depth: f32) -> Rgb {
    if h < 0.0 {
        diverging(-(-h / max_depth).sqrt())
    } else {
        diverging((h / max_land).sqrt().max(0.02))
    }
}

/// Maps v to 0–1 on a log scale between lo and hi.
fn log_scale(v: f32, lo: f32, hi: f32) -> f32 {
    if v.is_nan() || v <= lo {
        return 0.0;
    }
    (v / lo).ln() / (hi / lo).ln()
}

/// Categorical hues for growth forms: greens get darker as plants get taller,
/// and lean to blue where they stand in water.
pub fn growth_form_colour(f: GrowthForm) -> Rgb {
    hex(match f {
        GrowthForm::Seaweed => 0x3987e5,
        GrowthForm::Crust => 0xc98500,
        GrowthForm::Herb => 0x9cc94a,
        GrowthForm::Shrub => 0x3fa35b,
        GrowthForm::Tree => 0x1f6b3a,
        GrowthForm::Reed => 0x7fd0b8,
        GrowthForm::Mangrove => 0x17807a,
        GrowthForm::Succulent => 0xd97fb0,
    })
}

/// Display colour of leaves with a pigment centred at `pigment_nm`, at a
/// given brightness (0–1).
pub fn leaf_colour(pigment_nm: f64, brightness: f64) -> Rgb {
    let rgb = dirtbox_planet::pigment_colour(pigment_nm, dirtbox_planet::OXYGENIC_RED_LIMIT_NM);
    // Exaggerate the hue a little: leaves reflect little light overall.
    let min = rgb.iter().copied().fold(f64::MAX, f64::min);
    let max = rgb.iter().copied().fold(1e-9, f64::max);
    let span = (max - min).max(1e-9);
    rgb.map(|c| {
        let v = (0.25 + 0.75 * (c - min) / span) * brightness;
        (v.clamp(0.0, 1.0).powf(1.0 / 2.2) * 255.0).round() as u8
    })
}

/// Cells without life on the life maps: dark water, grey land.
/// Oxygen in the surface layer of a cell's lakes and in the deepest one they
/// have, mg per litre, if they cover 1% of it or more.
pub fn lake_oxygen(state: &WorldState, cell: u32) -> Option<(f64, f64)> {
    let (life, c, i) = (&state.life, &state.climate, cell as usize);
    let shape = life.shape(cell);
    if shape.lake < 0.01 {
        return None;
    }
    let depth = c.land.lake_depth(c.geometry(), i);
    let top = c.lakes.top[i].min(depth);
    let oxygen = |habitat, thick: f64| life.pool_in(cell, habitat, pool::O2) / thick * 32.0;
    let above = oxygen(Habitat::Lake, top.max(1e-3));
    let below = if shape.share(Habitat::Depths) > 0.0 && depth - top > 1e-3 {
        oxygen(Habitat::Depths, depth - top)
    } else {
        above
    };
    Some((above, below))
}

fn empty(ocean: bool) -> Rgb {
    hex(if ocean { ZONE_OCEAN } else { PLAIN })
}

/// Approximate true colour of the surface, with clouds on top. Dense
/// microbial life greens the water and darkens the land.
fn satellite(state: &WorldState, i: usize) -> Rgb {
    let c = &state.climate;
    let t = &state.terrain;
    let cell = i as u32;
    let life = log_scale(state.life.biomass(cell) as f32, 0.02, 2.0);
    let surface = if t.is_ocean(cell) {
        if c.is_ice_covered(cell) {
            hex(0xdde4ea)
        } else {
            let depth = (-t.height_above_sea(cell) / 5000.0).clamp(0.0, 1.0) as f32;
            let water = lerp(hex(0x2f6d8f), hex(0x0b2340), depth.sqrt());
            lerp(water, hex(0x2e7d5b), life * 0.7)
        }
    } else {
        let wet = c.land.ground_wetness(i) as f32;
        let height = (t.height_above_sea(cell) / 5000.0).clamp(0.0, 1.0) as f32;
        let ground = lerp(hex(0xc8aa78), hex(0x6e5b48), wet);
        let ground = lerp(ground, hex(0x8c8782), height);
        let ground = lerp(ground, hex(0x4a4a33), life * 0.6);
        // Plants, coloured by what their pigments reflect; forests are darker
        // (their crowns shade each other).
        let veg = &state.vegetation;
        let cover = 1.0 - (-0.5 * veg.leaf_area()[i] as f32).exp();
        let canopy = (veg.canopy_height(cell) as f32 / 15.0).clamp(0.0, 1.0);
        let leaves = veg.dominant(cell).map_or(hex(0x7d9a46), |c| {
            leaf_colour(
                veg.lineage(c.lineage).unwrap().genome.pigment as f64,
                0.6 - 0.35 * canopy.sqrt() as f64,
            )
        });
        let ground = lerp(ground, leaves, cover * 0.95);
        let snow = (c.snow(i) / 60.0).clamp(0.0, 1.0) as f32;
        let ground = lerp(ground, hex(0xd3e2ea), c.glaciers.share(i) as f32);
        let ground = lerp(ground, hex(0xf2f4f6), snow);
        // Big rivers show as blue threads.
        let river = log_scale(c.land.discharge[i] as f32, 2_000.0, 200_000.0);
        let water = (river * 0.8).max(c.land.lake_share[i] as f32);
        lerp(ground, hex(0x2f6d8f), water)
    };
    // Only properly cloudy skies show, so storm belts and clear deserts stand out.
    let cloud = c.cloud[i] as f32;
    let cover = ((cloud - 0.5) / 0.45).clamp(0.0, 1.0);
    lerp(
        surface,
        hex(0xf4f6f8),
        cover * cover * (3.0 - 2.0 * cover) * 0.85,
    )
}

/// Text for one cell's overlay value.
pub fn describe(overlay: Overlay, value: f32) -> Option<String> {
    if value.is_nan() {
        return None;
    }
    Some(match overlay {
        Overlay::Satellite
        | Overlay::Plain
        | Overlay::ClimateZones
        | Overlay::CellArea
        | Overlay::Plates
        | Overlay::Rock
        | Overlay::Metabolism => {
            return None;
        }
        Overlay::CrustAge if value < 0.0 => return None,
        Overlay::CrustAge => format!("{value:.0} Myr"),
        Overlay::CrustThickness => format!("{value:.1} km"),
        Overlay::HeatFlow => format!("{value:.0} mW/m²"),
        Overlay::Volcanoes | Overlay::Erosion => format!("{} m/Myr", significant(value)),
        Overlay::Biomass => format!("{} g C/m²", significant(value)),
        Overlay::LeafCover => format!("LAI {value:.2}"),
        Overlay::CanopyHeight => format!("{} m", significant(value)),
        Overlay::GrowthForms => return None,
        Overlay::LeafColour => format!("pigment centred at {value:.0} nm"),
        Overlay::Animals => format!("{} animals/km²", significant(value)),
        Overlay::Diversity => format!("{value:.1} strains (effective)"),
        Overlay::Oxygen => format!("{}% of saturation", significant(value)),
        Overlay::LakeOxygen => format!("{value:.1} mg/L"),
        Overlay::Methane => format!("{} g CH₄/m² a year", significant(value)),
        Overlay::Peat => format!("{} kg C/m²", significant(value)),
        Overlay::Organics => format!("{} mol C/m²", significant(value)),
        Overlay::Nutrients => format!("{} mol/m² (P-equivalent)", significant(value)),
        Overlay::Elevation if value < 0.0 => format!("{} m below sea level", group(-value)),
        Overlay::Elevation => format!("{} m above sea level", group(value)),
        Overlay::Temperature => format!("{value:.1} °C"),
        Overlay::Precipitation => format!("{value:.1} mm/day"),
        Overlay::AnnualPrecipitation => format!("{} mm/yr", group(value)),
        Overlay::Wind => format!("{value:.1} m/s"),
        Overlay::Clouds => format!("{value:.0}%"),
        Overlay::SnowIce => format!("{value:.2} m"),
        Overlay::Rivers => format!("{} m³/s", group(value)),
        Overlay::SurfaceWater => format!("{value:.1}% of the land"),
        Overlay::Groundwater => format!("{} m down", significant(value)),
        Overlay::Salinity => format!("{} g/kg", significant(value)),
        Overlay::FrozenGround if value < 0.0 => return None,
        Overlay::FrozenGround => FROZEN[value as usize].0.into(),
        Overlay::Tides => format!("{} m", significant(value)),
        Overlay::Sunlight => format!("{value:.0} W/m²"),
        Overlay::Latitude => format!(
            "{:.1}° {}",
            value.abs(),
            if value >= 0.0 { "N" } else { "S" }
        ),
    })
}

/// Three significant figures, readable at any magnitude.
pub fn significant(v: f32) -> String {
    if v == 0.0 {
        "0".into()
    } else if v.abs() >= 100.0 {
        group(v)
    } else if v.abs() >= 0.01 {
        let decimals = if v.abs() >= 10.0 {
            1
        } else if v.abs() >= 1.0 {
            2
        } else {
            3
        };
        format!("{v:.decimals$}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string()
    } else {
        format!("{v:.2e}")
    }
}

/// 12345.6 → "12,346".
pub fn group(v: f32) -> String {
    let s = format!("{:.0}", v.abs());
    let mut out = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if v < 0.0 { format!("-{out}") } else { out }
}

/// Compass direction a wind blows *from*, for a tangent vector at a point.
pub fn wind_from(grid: &GeodesicGrid, cell: u32, wind: Vec3) -> String {
    let (east, north) = grid.east_north(cell);
    let (u, v) = (wind.dot(east), wind.dot(north));
    if (u * u + v * v).sqrt() < 0.2 {
        return "calm".into();
    }
    // Direction the air comes from, clockwise from north.
    let bearing = (-u).atan2(-v).to_degrees().rem_euclid(360.0);
    const NAMES: [&str; 8] = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"];
    NAMES[((bearing + 22.5) / 45.0) as usize % 8].into()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ramps_hit_their_endpoints() {
        assert_eq!(sequential(0.0), hex(SEQUENTIAL[0]));
        assert_eq!(sequential(1.0), hex(SEQUENTIAL[12]));
        assert_eq!(diverging(0.0), hex(DIVERGING_MIDPOINT));
        assert_eq!(diverging(-1.0), hex(DIVERGING_NEGATIVE));
        assert_eq!(diverging(1.0), hex(DIVERGING_POSITIVE));
    }

    #[test]
    fn log_scale_bounds() {
        assert_eq!(log_scale(0.0, 1.0, 100.0), 0.0);
        assert_eq!(log_scale(f32::NAN, 1.0, 100.0), 0.0);
        assert!((log_scale(10.0, 1.0, 100.0) - 0.5).abs() < 1e-6);
    }

    #[test]
    fn wind_direction_names() {
        let grid = GeodesicGrid::new(4);
        let (east, north) = grid.east_north(10);
        // Air moving east comes from the west.
        assert_eq!(wind_from(&grid, 10, east * 5.0), "W");
        assert_eq!(wind_from(&grid, 10, north * -5.0), "N");
        assert_eq!(wind_from(&grid, 10, Vec3::ZERO), "calm");
    }

    #[test]
    fn three_significant_figures() {
        assert_eq!(significant(379.866), "380");
        assert_eq!(significant(6.461), "6.46");
        assert_eq!(significant(27.92), "27.9");
        assert_eq!(significant(0.0526), "0.053");
        assert_eq!(significant(1234.0), "1,234");
    }

    #[test]
    fn grouping() {
        assert_eq!(group(1234567.0), "1,234,567");
        assert_eq!(group(-1200.0), "-1,200");
    }
}
