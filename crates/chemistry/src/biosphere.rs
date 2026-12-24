//! The planet's microbial biosphere: per-cell pools and strain fields, the
//! abiotic chemistry around them, dispersal, and the atmosphere they share.

use rayon::prelude::*;

use dirtbox_climate::Climate;
use dirtbox_climate::transport::Geometry;
use dirtbox_core::Rng;
use dirtbox_core::consts::{FREEZING_FRESH, FRESH_WATER_DENSITY};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::astronomy::{daily_mean_insolation, instantaneous_insolation};
use dirtbox_planet::{PlanetParams, Terrain};

use crate::events::{LifeEvent, Milestone};
use crate::genome::{Genome, MODULE_COUNT, Module};
use crate::habitat::{
    HABITATS, Habitat, Layer, MIN_IMMIGRANT, Parcel, Shape, Spot, reshape, seep, stir,
};
use crate::metabolism::{
    self, CO2, CellEnv, DAY, EXPORT_FRACTION, H2, MIN_BIOMASS, N_PER_C, NIT, O2, O2_SATURATION,
    O2_TODAY, OM, P_PER_C, PHOS, POOLS, RED, SLOTS, YEAR, oxygen_solubility,
};
use crate::params::{LifeParams, MutationRates};
use crate::registry::{EMPTY, Registry, StrainId, StrainRecord};

const LIFE_DOMAIN: u64 = 0x11FE;
/// A module runs well enough to count toward a milestone, 0–1.
const ESTABLISHED_EFFICIENCY: f64 = 0.2;
/// Living carbon on land that counts as colonised, mol C (≈1 g C m⁻² over
/// Earth's land).
const LAND_COLONISED: f64 = 1.0e13;
/// Mean molar mass of air used to convert moles to partial pressure, kg mol⁻¹.
/// Using one constant keeps the conversion linear, so moles are conserved
/// exactly; for air that isn't mostly N₂/O₂ it is an approximation.
pub const AIR_MOLAR_MASS: f64 = 0.028_97;
/// Grids smaller than this run the per-cell work on one thread.
const PARALLEL_MIN: usize = 2_048;
/// Most a strain's mobility multiplies dispersal by.
const MAX_MOBILITY: f64 = 3.0;

// Abiotic sources, mol m⁻² per year.
/// Organics made by UV light and lightning in an oxygen-free sky, at Earth's light.
const UV_ORGANICS: f64 = 3.0e-4;
const LIGHTNING_NITROGEN: f64 = 3.0e-4;
/// At full vent strength.
const VENT_H2: f64 = 0.3;
const VENT_REDUCTANT: f64 = 1.0;
const VENT_ORGANICS: f64 = 0.1;
const VENT_NITROGEN: f64 = 0.02;
const VENT_PHOSPHORUS: f64 = 0.002;
/// Dissolved iron welling up from an anoxic deep ocean, at Earth's tectonics.
const UPWELLING_REDUCTANT: f64 = 0.02;
/// Rock weathering on wet land.
const WEATHERING_PHOSPHORUS: f64 = 5.0e-4;
/// Reducing volcanic gases that consume atmospheric O₂, mol per year at
/// Earth's tectonics.
const VOLCANIC_O2_SINK: f64 = 2.0e12;

// Abiotic sinks.
const REDUCTANT_OXIDATION_DAYS: f64 = 10.0;
const REDUCTANT_MINERAL_YEARS: f64 = 50.0;
const ORGANIC_OXIDATION_PER_YEAR: f64 = 0.2;
const ORGANIC_DECAY_PER_YEAR: f64 = 0.05;
const ORGANIC_BURIAL_PER_YEAR: f64 = 0.002;
const H2_ESCAPE_DAYS: f64 = 30.0;
/// Gas exchange across the sea surface, m per day.
const PISTON_VELOCITY: f64 = 4.0;
/// Runoff that would carry off what the ground holds, kg m⁻²: nitrogen that
/// roots can reach (most of it in humus, so that natural rivers carry about
/// 1 g m⁻³), phosphorus (which clings to clay, so that they carry only some
/// 10 mg m⁻³), dissolved organics (natural rivers bring the sea about 2 g of
/// carbon a year from each m² of land), and microbes.
const HOLDS_NITROGEN: f64 = 7.0e4;
const HOLDS_PHOSPHORUS: f64 = 7.5e5;
const HOLDS_ORGANICS: f64 = 1.0e3;
const HOLDS_MICROBES: f64 = 1.0e6;
/// Methane lifetime in today's air, years (much longer without oxygen).
const CH4_LIFETIME: f64 = 12.0;

/// Phosphate in the deep ocean at the start, mol m⁻³ (as on Earth).
const DEEP_P: f64 = 2.2e-3;
/// Mean depth of the ocean below the mixed layer, m.
const DEEP_DEPTH: f64 = 3_700.0;

// Inland waters.
/// Water that stands in a marsh, and water in the mud below that roots and
/// microbes live in, m.
const MARSH_WATER: f64 = 0.15;
const MUD_WATER: f64 = 0.3;
/// Gas exchange of water that reeds shelter from the wind, m per day.
const MARSH_PISTON: f64 = 0.5;
/// What is dissolved passes between water and mud only by diffusion
/// (2 × 10⁻⁹ m² s⁻¹) through the top few centimetres, m per day.
const MUD_PISTON: f64 = 0.005;
/// Speed at which worms and roots stir cells into mud and out of it, m per day
/// (10 cm² a year over 10 cm).
const MUD_STIRS: f64 = 3.0e-5;
/// Cells that find room in pores too fine for their hunters, mol C per m³ of
/// water in the mud. It holds about 10⁹ of 20 fg in each cm³ almost wherever
/// one looks (Schmidt et al. 1998).
const MUD_SHELTERS: f64 = 1.7;
/// Pace of life in ice.
const PACE_IN_ICE: f64 = 0.05;
/// Share of dead plankton that is not dissolved at once but sinks, how fast,
/// m per day, and how fast it rots on the way, per day.
const PARTICLES: f64 = 0.6;
const SINKING: f64 = 1.0;
const ROTS_SINKING: f64 = 0.05;
/// Light that clear lake water takes, per m, and what organics dissolved in
/// it take, per m per mol C m⁻³ (Morris et al. 1995).
const CLEAR_WATER: f64 = 0.1;
const BROWN_WATER: f64 = 2.6;
/// Organics that settle into the mud of a lake for good, per year.
const LAKE_BURIAL_PER_YEAR: f64 = 0.1;
/// Speed at which nutrients settle out of lakes into their mud, m per year
/// (Vollenweider 1976).
const SETTLING: f64 = 10.0;
/// Phosphorus in the lakes of a new world, mol m⁻³ (30 mg m⁻³).
const LAKE_P: f64 = 1.0e-3;
/// Mixing along a lake, m² s⁻¹.
const LAKE_CURRENTS: f64 = 1.0e3;
/// Sea or lake freshened by a river, m² per m³ s⁻¹: a plume 5 m thick that lasts
/// about five days.
const PLUME: f64 = 8.6e4;
/// Share of a coastal cell that sea spray salts, besides its tidal flats.
const SPRAYED: f64 = 0.01;
/// Oxygen, relative to today's, that shows that life is old, and how well a
/// kind must suit a place to be found there from the start, 0–1.
const OLD_AIR: f64 = 0.01;
const LIVEABLE: f64 = 0.2;
/// Different strains that a river carries at once.
const RIVER_CREW: usize = 2 * SLOTS;

/// Everything the biosphere reads from the rest of the world.
pub struct Environment<'a> {
    pub grid: &'a GeodesicGrid,
    pub terrain: &'a Terrain,
    pub climate: &'a Climate,
    pub planet: &'a PlanetParams,
    /// Planet time at the start of the step, s.
    pub start: f64,
}

/// Change in the atmosphere's gases, mol.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AtmosphereChange {
    pub co2: f64,
    pub ch4: f64,
    pub o2: f64,
    pub n2: f64,
}

impl AtmosphereChange {
    pub fn add(&mut self, o: &AtmosphereChange) {
        self.co2 += o.co2;
        self.ch4 += o.ch4;
        self.o2 += o.o2;
        self.n2 += o.n2;
    }

    /// Applies the change to the planet's partial pressures.
    pub fn apply(&self, planet: &mut PlanetParams) {
        let k = 1.0 / moles_per_bar(planet);
        let a = &mut planet.atmosphere;
        a.co2 = (a.co2 + self.co2 * k).max(0.0);
        a.ch4 = (a.ch4 + self.ch4 * k).max(0.0);
        a.o2 = (a.o2 + self.o2 * k).max(0.0);
        a.n2 = (a.n2 + self.n2 * k).max(0.0);
    }
}

/// Share of the Sun's harsh ultraviolet (UV-B and UV-C) that reaches the
/// ground, for oxygen at `air_oxygen` × today's level. Oxygen builds an
/// ozone layer, and absorption grows exponentially with the ozone column:
/// a few thousandths of today's oxygen already blocks most of it.
pub fn uv_exposure(air_oxygen: f64) -> f64 {
    (-air_oxygen.max(0.0) / 0.003).exp()
}

/// Moles of gas per bar of partial pressure on this planet.
pub fn moles_per_bar(planet: &PlanetParams) -> f64 {
    1.0e5 * planet.body.surface_area() / (planet.body.gravity() * AIR_MOLAR_MASS)
}

/// Global numbers after each step.
#[derive(Clone, Debug, Default)]
pub struct LifeStats {
    /// Living biomass, mol C.
    pub biomass: f64,
    pub ocean_biomass: f64,
    pub land_biomass: f64,
    /// Biomass of strains carrying each module, mol C.
    pub module_biomass: [f64; MODULE_COUNT],
    /// Biomass of strains that run each module well (efficiency ≥ 0.2),
    /// mol C: a module counts as established once these are common.
    pub module_established: [f64; MODULE_COUNT],
    /// Biomass of complex (endosymbiotic) cells, mol C.
    pub complex_biomass: f64,
    /// Strains alive now.
    pub strains: usize,
    /// Cells with any life.
    pub occupied_cells: usize,
    /// Carbon fixed by autotrophs, mol C per planet year (last step's rate).
    pub productivity: f64,
    /// Organic carbon dissolved in water and soil, mol C.
    pub organics: f64,
    /// Carbon buried in sediments so far, mol C.
    pub buried: f64,
    /// Biomass by habitat, sea (first) apart from soil (last), mol C.
    pub habitat_biomass: [f64; HABITATS + 1],
    /// Methane released over about the last planet year by the same, mol per
    /// planet year.
    pub methane: [f64; HABITATS + 1],
}

pub struct Biosphere {
    pub params: LifeParams,
    seed: u64,
    steps: u64,
    /// What lives and what is dissolved in each [`Habitat`].
    layers: [Layer; HABITATS],
    /// How each cell was divided in the last step.
    shapes: Vec<Shape>,
    /// Methane that each cell gave off over about the last planet year,
    /// mol m⁻² per planet year, by habitat.
    methane: Vec<[f64; HABITATS]>,
    /// Nutrients in the deep ocean, mol.
    deep_n: f64,
    deep_p: f64,
    buried_c: f64,
    /// Nitrogen and phosphorus that rock, vents and the player have supplied
    /// so far, mol.
    supplied: [f64; 2],
    registry: Registry,
    /// Atmospheric change not yet handed back (seeding).
    pending: AtmosphereChange,
    stats: LifeStats,
    events: Vec<LifeEvent>,
    reached: Vec<Milestone>,
    extinct: bool,
    /// Planet time at the end of the last step, s.
    time: f64,
    /// Cell latitudes, cached.
    latitudes: Vec<f64>,
    /// Usable light at the surface in the last step, W m⁻².
    light: Vec<f64>,
}

/// What one cell's step hands back to the planet.
#[derive(Default)]
struct CellResult {
    exchange: metabolism::CellExchange,
    /// Gas fluxes into the atmosphere, mol m⁻².
    co2: f64,
    o2: f64,
    n2_fixed_abiotic: f64,
    /// Nitrogen and phosphorus from rock and vents.
    supplied: [f64; 2],
    buried: f64,
}

/// What one cell's step hands back, all habitats together.
#[derive(Default)]
struct CellSum {
    change: AtmosphereChange,
    export_n: f64,
    export_p: f64,
    buried: f64,
    fixed: f64,
    supplied: [f64; 2],
    methane: [f64; HABITATS],
    spawns: Vec<(Habitat, metabolism::Spawn)>,
}

/// What a habitat offers in one cell, besides its pools.
struct Site {
    /// Depth of water, m (soil: 0, it breathes air).
    depth: f64,
    /// Gas exchange with the air, m per day.
    piston: f64,
    /// Oxygen that the water holds in balance with the air, mol m⁻³.
    saturated: f64,
    /// Organics buried per year.
    burial: f64,
    /// Time in which hydrogen escapes, days.
    h2_escapes: f64,
    env: CellEnv,
}

/// The water that microbes live in.
struct Water {
    /// K; liquid under ice.
    temperature: f64,
    /// g/kg.
    salinity: f64,
}

impl Water {
    fn of(c: &Climate, terrain: &Terrain, i: usize, habitat: Habitat) -> Self {
        let (temperature, salt) = match habitat {
            Habitat::Ground if terrain.ocean_mask()[i] => {
                (c.temperature[i].max(271.4), c.salt.sea_surface(i))
            }
            Habitat::Ground | Habitat::Marsh | Habitat::Mud => (c.temperature[i], c.salt.ground[i]),
            Habitat::Lake => (c.lakes.surface[i], c.salt.lake_salinity[i]),
            Habitat::Depths => (c.lakes.deep[i], c.salt.lake_salinity[i]),
        };
        Self {
            temperature,
            salinity: salt * 1e3,
        }
    }
}

/// Gas exchange of a lake under a wind of `speed` m s⁻¹, m per day (Cole &
/// Caraco 1998).
fn lake_piston(speed: f64) -> f64 {
    0.24 * (2.07 + 0.215 * speed.powf(1.7))
}

/// Share of each sea cell, or of the lakes in each land cell, that rivers
/// freshen.
fn estuaries(env: &Environment) -> Vec<f64> {
    let climate = env.climate;
    let (geo, land, drainage) = (climate.geometry(), &climate.land, climate.drainage());
    let ocean = env.terrain.ocean_mask();
    let outlet = |c: usize| land.lake_cells(c).map(|cells| cells[0]);
    let mut share = vec![0.0; geo.area.len()];
    for &c in &drainage.order {
        let i = c as usize;
        // Brooks that rise around a lake.
        share[i] += PLUME * land.annual_runoff(i) * geo.area[i] / FRESH_WATER_DENSITY;
        if let Some(r) = drainage.receiver[i]
            && (outlet(i).is_none() || outlet(i) != outlet(r as usize))
        {
            share[r as usize] += PLUME * land.annual_discharge(i);
        }
    }
    for (i, s) in share.iter_mut().enumerate() {
        let water = if ocean[i] { 1.0 } else { land.lake_share[i] };
        *s = if water > 0.0 {
            (*s / (water * geo.area[i])).min(0.5)
        } else {
            0.0
        };
    }
    share
}

/// Everything about a step that all cells share.
struct Scene<'a> {
    env: &'a Environment<'a>,
    registry: &'a Registry,
    rates: &'a MutationRates,
    seed: u64,
    tick: u64,
    dt: f64,
    geologic_years: f64,
    /// Starlight at the surface, W m⁻².
    light: &'a [f64],
    bands: [f64; dirtbox_planet::stars::BANDS],
    estuaries: Vec<f64>,
    /// Depth of the sea's mixed layer, m.
    mixed: f64,
    /// Oxygen in the air, relative to today's.
    air_oxygen: f64,
    /// Gas that one m² can draw from the air in a step, mol m⁻².
    co2_share: f64,
    o2_share: f64,
    co2_factor: f64,
    n2_factor: f64,
    uv: f64,
    deep_oxic: f64,
}

impl Scene<'_> {
    /// What `habitat` offers in cell `i`. `pools` are its own, per m² of it,
    /// and `dimmed` is the optical depth of the water above it.
    fn site(&self, i: usize, habitat: Habitat, pools: &[f64], dimmed: f64) -> Site {
        let c = self.env.climate;
        let ocean = self.env.terrain.ocean_mask()[i];
        let land = &c.land;
        let sea = self.env.planet.terrain.ocean_salinity * 1e3;
        let t = c.temperature[i];
        let shaded = self.light[i] * (-0.5 * c.canopy[i]).exp();
        // Ground that is frozen hard has hardly any water to live in.
        let paces = |frozen: bool| if frozen { PACE_IN_ICE } else { 1.0 };
        let coast = c.coasts.flats.get(i).copied().unwrap_or(0.0);
        let water = Water::of(c, self.env.terrain, i, habitat);
        let mut env = CellEnv {
            sinks: 0.0,
            sinks_carbon: 0.0,
            column: 1.0,
            salinity: water.salinity,
            brackish: 0.0,
            meets: sea,
            murk: 0.0,
            shelter: 0.0,
            temperature: water.temperature,
            wetness: 1.0,
            pace: paces(t < 271.15),
            light: shaded,
            bands: self.bands,
            vent: 0.0,
            oxygen: self.air_oxygen,
            oxic: 1.0,
            co2_factor: self.co2_factor,
            dt: self.dt,
            geologic_years: self.geologic_years,
        };
        let (mut depth, mut piston, mut burial, mut h2_escapes) = (0.0, 0.0, 0.0, 3.0);
        match habitat {
            Habitat::Ground if ocean => {
                env.sinks = EXPORT_FRACTION;
                env.brackish = self.estuaries[i];
                env.meets = 0.05;
                env.pace = 1.0;
                env.light = self.light[i];
                env.vent = self.env.terrain.vents[i];
                depth = self.mixed;
                let open = if c.is_ice_covered(i as CellId) {
                    0.1
                } else {
                    1.0
                };
                piston = PISTON_VELOCITY * open;
                burial = ORGANIC_BURIAL_PER_YEAR;
                h2_escapes = H2_ESCAPE_DAYS;
            }
            Habitat::Ground => {
                env.wetness = land.soil_wetness(i);
                env.vent = self.env.terrain.vents[i];
                if coast > 0.0 {
                    env.brackish = (coast + SPRAYED).min(1.0);
                }
            }
            Habitat::Marsh => {
                env.brackish = coast;
                depth = MARSH_WATER;
                // Ice seals it, all but the cracks.
                piston = MARSH_PISTON * if t < 271.15 { 0.1 } else { 1.0 };
                h2_escapes = depth / piston;
                env.murk = (CLEAR_WATER + BROWN_WATER * pools[OM].max(0.0) / depth) * depth;
                env.sinks = PARTICLES * SINKING / (SINKING + ROTS_SINKING * depth);
                env.sinks_carbon = env.sinks;
            }
            Habitat::Mud => {
                env.brackish = coast;
                env.light = 0.0;
                env.shelter = MUD_SHELTERS * MUD_WATER;
                depth = MUD_WATER;
                // As bubbles, and through the hollow stems of reeds.
                h2_escapes = H2_ESCAPE_DAYS;
            }
            Habitat::Lake | Habitat::Depths => {
                let whole = land.lake_depth(c.geometry(), i);
                let top = c.lakes.top[i].min(whole);
                let ice = c.lakes.ice[i];
                let deep = habitat == Habitat::Depths;
                // Guard: a puddle has some depth.
                depth = if deep { whole - top } else { top }.max(0.01);
                env.brackish = self.estuaries[i];
                env.meets = c.salt.ground[i] * 1e3;
                env.pace = paces(ice >= whole);
                env.murk = (CLEAR_WATER + BROWN_WATER * pools[OM].max(0.0) / depth) * depth;
                // The light vector counts snow on the ground around the lake;
                // ice and the snow on it are counted here.
                let sky = self.light[i] / snow_dims(c, i);
                let covered = if ice > 0.05 {
                    0.5 * (-1.5 * ice).exp()
                } else {
                    1.0
                };
                env.light = sky * covered * (-dimmed).exp();
                burial = LAKE_BURIAL_PER_YEAR;
                if deep {
                    h2_escapes = f64::INFINITY;
                } else {
                    env.sinks = PARTICLES * SINKING / (SINKING + ROTS_SINKING * depth);
                    env.sinks_carbon = env.sinks;
                    if ice <= 0.05 {
                        piston = lake_piston(c.wind[i].length());
                    }
                    h2_escapes = depth / piston;
                }
            }
        }
        let saturated =
            oxygen_solubility(env.temperature - FREEZING_FRESH, env.salinity) * self.air_oxygen;
        if depth > 0.0 {
            env.column = depth / self.mixed;
            let held = pools[O2].max(0.0);
            if habitat == Habitat::Mud && saturated > 0.0 {
                // Oxygen that soaks into mud from above and is used up on the
                // way fades with the square of depth, so what the mud holds
                // tells how deep it gets.
                env.oxic = (3.0 * held / (saturated * depth)).clamp(1e-6, 1.0);
            }
            env.oxygen = held / (O2_SATURATION * depth * env.oxic);
        }
        Site {
            depth,
            piston,
            saturated,
            burial,
            h2_escapes,
            env,
        }
    }

    /// Lives through one step in one cell.
    fn run_cell(&self, i: usize, shape: &mut Shape, mut spots: [Spot; HABITATS]) -> CellSum {
        let climate = self.env.climate;
        let new = Shape::of(climate, self.env.terrain, i);
        reshape(self.registry, &mut spots, shape, &new);
        *shape = new;
        let years = self.dt / YEAR;
        let mut sum = CellSum::default();
        let mut dimmed = 0.0;
        for habitat in Habitat::ALL {
            let h = habitat.index();
            let share = shape.share(habitat);
            if share <= 0.0 {
                continue;
            }
            // Life happens per m² of the habitat, the books are per m² of cell.
            spots[h].bio.iter_mut().for_each(|b| *b /= share);
            spots[h].pools.iter_mut().for_each(|p| *p /= share);
            let site = self.site(i, habitat, spots[h].pools, dimmed);
            if habitat == Habitat::Lake {
                let cells: f64 = spots[h].bio.iter().sum();
                dimmed = site.env.murk + cells / metabolism::SHADING_BIOMASS;
            }
            let r = self.live(i, habitat, &site, &mut spots[h]);
            spots[h].bio.iter_mut().for_each(|b| *b *= share);
            spots[h].pools.iter_mut().for_each(|p| *p *= share);

            sum.change.co2 += r.co2 * share;
            sum.change.o2 += (r.o2 + r.exchange.o2) * share;
            sum.change.ch4 += r.exchange.ch4 * share;
            sum.change.n2 -= 0.5 * (r.exchange.n_fixed + r.n2_fixed_abiotic) * share;
            sum.methane[h] = r.exchange.ch4 * share;
            sum.buried += r.buried * share;
            for (all, new) in sum.supplied.iter_mut().zip(r.supplied) {
                *all += new * share;
            }
            sum.fixed += r.exchange.fixed * share;
            let x = r.exchange;
            let sunk = [x.export_c * share, x.export_n * share, x.export_p * share];
            for mut s in x.spawns {
                s.biomass *= share;
                sum.spawns.push((habitat, s));
            }
            if matches!(habitat, Habitat::Marsh | Habitat::Lake) {
                // Into the mud or the depths, or stirred up again from the bed.
                let below = match habitat {
                    Habitat::Marsh => Habitat::Mud,
                    _ if shape.deep > 0.0 => Habitat::Depths,
                    _ => Habitat::Lake,
                }
                .index();
                for (k, amount) in [OM, NIT, PHOS].into_iter().zip(sunk) {
                    spots[below].pools[k] += amount;
                }
            } else {
                sum.export_n += sunk[1];
                sum.export_p += sunk[2];
            }
            if matches!(habitat, Habitat::Lake | Habitat::Depths) {
                // Nutrients settle into the mud, which is the cell's ground.
                let settles = 1.0 - (-SETTLING * years / site.depth).exp();
                for k in [NIT, PHOS] {
                    let mud = spots[h].pools[k] * settles;
                    spots[h].pools[k] -= mud;
                    spots[0].pools[k] += mud;
                }
            }
        }
        if shape.deep > 0.0 {
            // Water that trades places between the layers, m.
            let top = climate.lakes.top[i];
            let deep = climate.land.lake_depth(climate.geometry(), i) - top;
            let both = 1.0 / top + 1.0 / deep;
            let water = (1.0 - (-climate.lakes.mixing[i] * self.dt * both).exp()) / both;
            let [_, _, _, lake, depths] = &mut spots;
            stir(self.registry, lake, depths, water / top, water / deep);
        }
        if shape.marsh > 0.0 {
            // Water that trades places with the mud's, and cells, m.
            let both = 1.0 / MARSH_WATER + 1.0 / MUD_WATER;
            let days = self.dt / DAY;
            let moved = |speed: f64| (1.0 - (-speed * days * both).exp()) / both;
            let (water, cells) = (moved(MUD_PISTON), moved(MUD_STIRS));
            let mut rises = mud_dissolves();
            rises.iter_mut().for_each(|r| *r *= water / MUD_WATER);
            let [_, marsh, mud, _, _] = &mut spots;
            seep(
                self.registry,
                [marsh, mud],
                &[water / MARSH_WATER; POOLS],
                &rises,
                [cells / MARSH_WATER, cells / MUD_WATER],
            );
        }
        sum
    }

    /// One step of life and chemistry in one habitat, per m² of it.
    fn live(&self, i: usize, habitat: Habitat, site: &Site, spot: &mut Spot) -> CellResult {
        let e = &site.env;
        let (years, days) = (self.dt / YEAR, self.dt / DAY);
        let terrain = self.env.terrain;
        let is_ocean = terrain.ocean_mask()[i];
        let soil = site.depth <= 0.0;
        let mut w = metabolism::working_pools(spot.pools, self.co2_share);
        if soil {
            w[O2] += self.o2_share;
        }
        // Each habitat draws its own luck; the first keeps the cell's own.
        let domain = LIFE_DOMAIN + ((habitat.index() as u64) << 32);
        let mut rng = Rng::stream(self.seed, domain, i as u64, self.tick);
        let mut out = CellResult {
            exchange: metabolism::step_cell(
                self.registry,
                e,
                spot.ids,
                spot.bio,
                &mut w,
                self.rates,
                &mut rng,
            ),
            ..Default::default()
        };

        // Sources.
        if soil || site.piston > 0.0 {
            let uv = UV_ORGANICS * years * self.uv * e.light / 150.0;
            let organics = (uv + VENT_ORGANICS * e.vent * years).min(0.5 * w[CO2].max(0.0));
            w[OM] += organics;
            w[CO2] -= organics;
            let lightning = LIGHTNING_NITROGEN * self.n2_factor * years;
            w[NIT] += lightning;
            out.n2_fixed_abiotic = lightning;
        }
        if is_ocean {
            let vent = e.vent;
            let tectonics = self.env.planet.terrain.tectonic_activity;
            w[H2] += VENT_H2 * vent * years;
            w[RED] +=
                (VENT_REDUCTANT * vent + UPWELLING_REDUCTANT * tectonics * self.deep_oxic) * years;
            out.supplied = [VENT_NITROGEN, VENT_PHOSPHORUS].map(|x| x * vent * years);
        } else if matches!(habitat, Habitat::Ground | Habitat::Mud) {
            out.supplied[1] =
                WEATHERING_PHOSPHORUS * terrain.fresh_rock(i) * e.wetness * e.pace * years;
        }
        w[NIT] += out.supplied[0];
        w[PHOS] += out.supplied[1];

        // Reductants burn oxygen quickly, or settle out as minerals.
        let r = w[RED].min(w[O2]).max(0.0) * (1.0 - (-days / REDUCTANT_OXIDATION_DAYS).exp());
        w[RED] -= r;
        w[O2] -= r;
        w[RED] *= (-years / REDUCTANT_MINERAL_YEARS).exp();
        // Organics oxidise slowly in oxygen, decay slowly without it, and some
        // are buried.
        let ox = (w[OM]
            * (1.0 - (-ORGANIC_OXIDATION_PER_YEAR * e.oxygen.min(1.0) * e.oxic * years).exp()))
        .min(w[O2].max(0.0));
        w[OM] -= ox;
        w[O2] -= ox;
        w[CO2] += ox;
        let decay = w[OM] * (1.0 - (-ORGANIC_DECAY_PER_YEAR * years).exp());
        w[OM] -= decay;
        w[CO2] += decay;
        out.buried = w[OM] * (1.0 - (-site.burial * years).exp());
        w[OM] -= out.buried;
        // Hydrogen escapes to the air and on to space.
        w[H2] *= (-days / site.h2_escapes).exp();

        // Oxygen: water trades with the air at its surface; soil breathes it
        // directly.
        if soil {
            out.o2 = w[O2] - self.o2_share;
            w[O2] = 0.0;
            w[RED] = 0.0;
        } else {
            let trades = 1.0 - (-site.piston * days / site.depth).exp();
            let flux = ((w[O2] - site.saturated * site.depth) * trades).max(-self.o2_share);
            w[O2] -= flux;
            out.o2 = flux;
        }
        out.co2 = metabolism::split_pools(&w, spot.pools) - self.co2_share;
        out
    }
}

/// Share of each pool in a marsh's mud that its water holds dissolved. Mud
/// clings to nutrients and organics as soil does.
fn mud_dissolves() -> [f64; POOLS] {
    let water = MUD_WATER * FRESH_WATER_DENSITY;
    let mut shares = [1.0; POOLS];
    shares[OM] = water / HOLDS_ORGANICS;
    shares[NIT] = water / HOLDS_NITROGEN;
    shares[PHOS] = water / HOLDS_PHOSPHORUS;
    shares
}

/// Share of the light that snow lets through to the ground.
fn snow_dims(climate: &Climate, i: usize) -> f64 {
    if climate.snow(i) > 20.0 { 0.1 } else { 1.0 }
}

impl Biosphere {
    /// An empty biosphere with abiotic pools set for the planet's current
    /// atmosphere. Call [`Biosphere::seed`] to start life.
    pub fn new(
        grid: &GeodesicGrid,
        terrain: &Terrain,
        climate: &Climate,
        planet: &PlanetParams,
        params: LifeParams,
        seed: u64,
    ) -> Self {
        let n = grid.cell_count();
        let oxygen = planet.atmosphere.o2 / O2_TODAY;
        let anoxic = oxygen < 0.01;
        // Without oxygen, little nitrate builds up: N is scarce until
        // something learns to fix it.
        let n_ratio = 16.0 * if anoxic { 0.25 } else { 1.0 };
        let o2_column = O2_SATURATION * params.mixed_layer * oxygen;
        let surface_p = DEEP_P * params.mixed_layer;
        let mut layers: [Layer; HABITATS] = std::array::from_fn(|_| Layer::new(n));
        layers[0].pools = (0..n)
            .map(|i| {
                let mut p = [0.0; POOLS];
                if terrain.ocean_mask()[i] {
                    p[RED] = if anoxic { 1.0 } else { 0.0 };
                    p[O2] = o2_column;
                    p[PHOS] = surface_p;
                    p[NIT] = surface_p * n_ratio;
                } else if anoxic {
                    // Raw rock: almost nothing for roots yet.
                    p[PHOS] = 0.005;
                    p[NIT] = 0.01;
                } else {
                    // An oxygenated world is assumed to have soils built by a
                    // long history of life. This is the part that comes round
                    // within a century: about a fifth of the 52 mol of
                    // nitrogen in Earth's soils (Post et al. 1985).
                    p[PHOS] = 0.5;
                    p[NIT] = 10.0;
                }
                p
            })
            .collect();
        let shapes: Vec<Shape> = (0..n).map(|i| Shape::of(climate, terrain, i)).collect();
        for (i, shape) in shapes.iter().enumerate() {
            // Waterlogged ground is as rich as the soil around it.
            for k in [NIT, PHOS] {
                let moved = layers[0].pools[i][k] * shape.marsh;
                layers[0].pools[i][k] -= moved;
                // What is dissolved is as strong in the water as in the mud.
                let water = mud_dissolves()[k] * MARSH_WATER / MUD_WATER;
                layers[1].pools[i][k] = moved * water / (1.0 + water);
                layers[2].pools[i][k] = moved / (1.0 + water);
            }
            let water = shape.lake * climate.land.lake_depth(climate.geometry(), i);
            let lakes = [
                (Habitat::Lake, 1.0 - shape.deep),
                (Habitat::Depths, shape.deep),
            ];
            for (habitat, share) in lakes {
                let h = habitat.index();
                layers[h].pools[i][PHOS] = LAKE_P * water * share;
                layers[h].pools[i][NIT] = LAKE_P * n_ratio * water * share;
                let w = Water::of(climate, terrain, i, habitat);
                let air = planet.atmosphere.o2 / O2_TODAY;
                let soluble = oxygen_solubility(w.temperature - FREEZING_FRESH, w.salinity);
                layers[h].pools[i][O2] = soluble * air * water * share;
            }
        }
        let r = planet.body.radius();
        let ocean_area: f64 = grid
            .cells()
            .filter(|&c| terrain.is_ocean(c))
            .map(|c| grid.area(c) * r * r)
            .sum();
        Self {
            params,
            seed,
            steps: 0,
            layers,
            shapes,
            methane: vec![[0.0; HABITATS]; n],
            deep_n: DEEP_P * DEEP_DEPTH * n_ratio * ocean_area,
            deep_p: DEEP_P * DEEP_DEPTH * ocean_area,
            buried_c: 0.0,
            supplied: [0.0; 2],
            registry: Registry::default(),
            pending: AtmosphereChange::default(),
            stats: LifeStats::default(),
            events: Vec::new(),
            reached: Vec::new(),
            extinct: false,
            time: 0.0,
            latitudes: Vec::new(),
            light: Vec::new(),
        }
    }

    pub fn registry(&self) -> &Registry {
        &self.registry
    }

    pub fn stats(&self) -> &LifeStats {
        &self.stats
    }

    pub fn events(&self) -> &[LifeEvent] {
        &self.events
    }

    pub fn has_reached(&self, m: Milestone) -> bool {
        self.reached.contains(&m)
    }

    pub fn is_alive(&self) -> bool {
        self.layers.iter().any(|l| l.bio.iter().any(|&b| b > 0.0))
    }

    pub fn cell_count(&self) -> usize {
        self.shapes.len()
    }

    /// How a cell is divided into habitats.
    pub fn shape(&self, cell: CellId) -> Shape {
        self.shapes[cell as usize]
    }

    /// A dissolved pool in a cell's sea surface or soil, mol per m² of cell
    /// (index from `metabolism`).
    pub fn pool(&self, cell: CellId, pool: usize) -> f64 {
        self.layers[0].pools[cell as usize][pool]
    }

    /// A dissolved pool in any habitat of a cell, mol per m² of that habitat;
    /// 0 if the cell has none.
    pub fn pool_in(&self, cell: CellId, habitat: Habitat, pool: usize) -> f64 {
        let share = self.shapes[cell as usize].share(habitat);
        if share > 0.0 {
            self.layers[habitat.index()].pools[cell as usize][pool] / share
        } else {
            0.0
        }
    }

    /// Methane that a cell gave off over about the last planet year,
    /// mol m⁻² per planet year.
    pub fn methane(&self, cell: CellId) -> f64 {
        self.methane[cell as usize].iter().sum()
    }

    /// Mutable access to the pools of every cell's sea surface or soil, for
    /// producers and animals that share them (roots taking up nutrients, dung
    /// returning them).
    pub fn pools_mut(&mut self) -> &mut [[f64; POOLS]] {
        &mut self.layers[0].pools
    }

    /// The same for each of the habitats that plants root in: soil (or the
    /// sea), the mud of marshes and the surface water of lakes.
    pub fn rooted_mut(&mut self) -> [&mut [[f64; POOLS]]; 3] {
        let [ground, _, mud, lake, _] = &mut self.layers;
        [&mut ground.pools, &mut mud.pools, &mut lake.pools]
    }

    /// Starlight at each cell's surface in the last step (daily mean, all
    /// wavelengths),
    /// W m⁻². Empty before the first step.
    pub fn light(&self) -> &[f64] {
        &self.light
    }

    /// The pools of one habitat of a cell, mol per m² of cell. Where the cell
    /// has no such habitat (any more), those of its soil or sea.
    pub fn pools_at(&mut self, cell: CellId, habitat: Habitat) -> &mut [f64; POOLS] {
        let c = cell as usize;
        let there = self.shapes[c].share(habitat) > 0.0;
        let h = if there { habitat.index() } else { 0 };
        &mut self.layers[h].pools[c]
    }

    /// Removes up to `amount` mol C per m² of cell of strain `id` from one of its
    /// habitats (with the nutrients it holds) and returns how much was taken.
    /// For what animals eat, and for colonies that leave the strain field to
    /// become multicellular organisms.
    pub fn take_biomass(
        &mut self,
        cell: CellId,
        habitat: Habitat,
        id: StrainId,
        amount: f64,
    ) -> f64 {
        let spot = self.layers[habitat.index()].spot(cell as usize);
        let Some(k) = spot.ids.iter().position(|&x| x == id) else {
            return 0.0;
        };
        let taken = amount.min(spot.bio[k]).max(0.0);
        spot.bio[k] -= taken;
        if spot.bio[k] < MIN_BIOMASS {
            let rest = spot.bio[k].max(0.0);
            spot.pools[OM] += rest;
            spot.pools[NIT] += rest * N_PER_C;
            spot.pools[PHOS] += rest * P_PER_C;
            spot.bio[k] = 0.0;
            spot.ids[k] = EMPTY;
        }
        taken
    }

    /// Records a milestone reached outside the biosphere (e.g. by producers).
    pub fn record_milestone(&mut self, m: Milestone, time: f64) {
        self.record(m, time);
    }

    /// The strains living in a cell's sea surface or soil with their biomass
    /// (mol C m⁻²), largest first.
    pub fn strains_in(&self, cell: CellId) -> Vec<(StrainId, f64)> {
        self.strains_at(cell, Habitat::Ground)
    }

    /// The strains living in one habitat of a cell with their biomass, mol C
    /// per m² of cell, largest first.
    pub fn strains_at(&self, cell: CellId, habitat: Habitat) -> Vec<(StrainId, f64)> {
        let mut v: Vec<_> = self.layers[habitat.index()]
            .strains(cell as usize)
            .collect();
        v.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        v
    }

    /// Living biomass in a cell's sea surface or soil, mol C m⁻².
    pub fn biomass(&self, cell: CellId) -> f64 {
        self.layers[0].biomass(cell as usize)
    }

    /// The strain with the most biomass in a cell's sea surface or soil.
    pub fn dominant(&self, cell: CellId) -> Option<StrainId> {
        self.strains_in(cell).first().map(|s| s.0)
    }

    /// Shannon diversity (effective number of strains, e^H) in a cell.
    pub fn diversity(&self, cell: CellId) -> f64 {
        let s = self.strains_in(cell);
        let total: f64 = s.iter().map(|x| x.1).sum();
        if total <= 0.0 {
            return 0.0;
        }
        let h: f64 = s
            .iter()
            .filter(|x| x.1 > 0.0)
            .map(|x| {
                let p = x.1 / total;
                -p * p.ln()
            })
            .sum();
        h.exp()
    }

    /// Nitrogen and phosphorus that rock and hydrothermal vents have supplied
    /// since the start, mol.
    pub fn nutrients_supplied(&self) -> [f64; 2] {
        self.supplied
    }

    /// Nitrogen and phosphorus in water, soil, microbes and the deep sea, mol.
    pub fn nutrient_inventory(&self, geo: &Geometry) -> [f64; 2] {
        let mut sum = [self.deep_n, self.deep_p];
        for l in &self.layers {
            for (i, p) in l.pools.iter().enumerate() {
                let b = l.biomass(i);
                sum[0] += (p[NIT] + b * N_PER_C) * geo.area[i];
                sum[1] += (p[PHOS] + b * P_PER_C) * geo.area[i];
            }
        }
        sum
    }

    /// Organic carbon, biomass and buried carbon on the planet, mol C. With
    /// atmospheric CO₂ and CH₄ this is conserved.
    pub fn carbon_inventory(&self, geo: &Geometry) -> f64 {
        let cells: f64 = self
            .layers
            .iter()
            .map(|l| {
                (0..l.pools.len())
                    .map(|i| (l.pools[i][OM] + l.biomass(i)) * geo.area[i])
                    .sum::<f64>()
            })
            .sum();
        cells + self.buried_c
    }

    /// Atmospheric change not yet handed back (from seeding); the caller
    /// applies it to the planet.
    pub fn take_pending(&mut self) -> AtmosphereChange {
        std::mem::take(&mut self.pending)
    }

    /// Feeds every value that defines the biosphere's state to `write`, for
    /// replay checks.
    pub fn hash_words(&self, write: &mut dyn FnMut(u64)) {
        write(self.steps);
        for l in &self.layers {
            for (&id, &b) in l.ids.iter().zip(&l.bio) {
                write(id as u64);
                write(b.to_bits());
            }
            for v in l.pools.iter().flatten() {
                write(v.to_bits());
            }
        }
        write(self.deep_n.to_bits());
        write(self.deep_p.to_bits());
        write(self.buried_c.to_bits());
        write(self.registry.total_ever());
    }

    /// Whether [`Self::seed`] starts with today's microbes in this air.
    pub fn seeds_modern(planet: &PlanetParams) -> bool {
        planet.atmosphere.o2 >= OLD_AIR * O2_TODAY
    }

    /// Starts life. In air without oxygen, base bacteria begin at the
    /// strongest vents (the warmest cells if there are none) and have to
    /// evolve everything else. Air with oxygen in it says that life is old: it
    /// starts with [`Genome::modern`], everywhere that each kind can live.
    /// Returns the cells seeded.
    pub fn seed(
        &mut self,
        grid: &GeodesicGrid,
        terrain: &Terrain,
        climate: &Climate,
        planet: &PlanetParams,
        now: f64,
    ) -> Vec<CellId> {
        let cells = if Self::seeds_modern(planet) {
            self.seed_modern(grid, terrain, climate, now)
        } else {
            self.seed_first(grid, terrain, climate, now)
        };
        self.census(grid, climate.geometry(), terrain);
        self.record(Milestone::LifeBegins, now);
        self.extinct = false;
        cells
    }

    fn seed_first(
        &mut self,
        grid: &GeodesicGrid,
        terrain: &Terrain,
        climate: &Climate,
        now: f64,
    ) -> Vec<CellId> {
        let mut cells: Vec<CellId> = grid.cells().filter(|&c| terrain.is_ocean(c)).collect();
        if cells.is_empty() {
            cells = grid.cells().collect();
        }
        let score =
            |c: CellId| terrain.vents[c as usize] * 1e3 + climate.temperature[c as usize] * 1e-3;
        cells.sort_by(|&a, &b| score(b).total_cmp(&score(a)).then(a.cmp(&b)));
        cells.truncate(self.params.seed_sites);
        let id = self.registry.insert(Genome::base_bacterium(), None, now);
        let (geo, amount) = (climate.geometry(), self.params.seed_biomass);
        for &c in &cells {
            self.sow(geo, c as usize, Habitat::Ground, id, amount);
        }
        cells
    }

    fn seed_modern(
        &mut self,
        grid: &GeodesicGrid,
        terrain: &Terrain,
        climate: &Climate,
        now: f64,
    ) -> Vec<CellId> {
        let geo = climate.geometry();
        let genomes = Genome::modern();
        for g in &genomes {
            // All this evolved long ago.
            for m in Module::ALL.into_iter().filter(|&m| g.has(m)) {
                self.reached.push(Milestone::Metabolism(m));
            }
        }
        self.reached.extend([
            Milestone::OxygenAppears,
            Milestone::OxygenRich,
            Milestone::ComplexCells,
            Milestone::LandColonised,
        ]);
        let ids: Vec<StrainId> = genomes
            .iter()
            .map(|g| self.registry.insert(g.clone(), None, now))
            .collect();
        let mut cells = Vec::new();
        for c in grid.cells() {
            let i = c as usize;
            let mut settled = false;
            for habitat in Habitat::ALL {
                let share = self.shapes[i].share(habitat);
                if share <= 0.0 {
                    continue;
                }
                let water = Water::of(climate, terrain, i, habitat);
                for (g, &id) in genomes.iter().zip(&ids) {
                    if metabolism::suits(g, water.temperature, water.salinity) > LIVEABLE
                        || (g.has(Module::Chemosynthesis) && terrain.vents[i] > 0.0)
                    {
                        self.sow(geo, i, habitat, id, self.params.seed_biomass * share);
                        settled = true;
                    }
                }
            }
            if settled {
                cells.push(c);
            }
        }
        cells
    }

    /// Introduces a population of any genome into a cell (for experiments and
    /// the player's seeding tools). Returns its id.
    pub fn introduce(
        &mut self,
        geo: &Geometry,
        cell: CellId,
        genome: Genome,
        biomass: f64,
        now: f64,
    ) -> StrainId {
        let id = self.registry.insert(genome, None, now);
        self.sow(geo, cell as usize, Habitat::Ground, id, biomass);
        id
    }

    /// Introduces an existing strain into any habitat of a cell, drawing its
    /// carbon from the air. Does nothing where the cell has no such habitat.
    pub fn sow(&mut self, geo: &Geometry, c: usize, habitat: Habitat, id: StrainId, b: f64) {
        if self.shapes[c].share(habitat) <= 0.0 {
            return;
        }
        let mut spot = self.layers[habitat.index()].spot(c);
        spot.place(&self.registry, id, b);
        spot.pools[NIT] -= b * N_PER_C;
        spot.pools[PHOS] -= b * P_PER_C;
        self.pending.co2 -= b * geo.area[c];
    }

    /// Brings `phosphorus` mol per m² of a habitat from outside, with the
    /// nitrogen that life takes up beside it, as fertiliser or sewage does.
    pub fn fertilise(&mut self, geo: &Geometry, c: usize, habitat: Habitat, phosphorus: f64) {
        let p = phosphorus * self.shapes[c].share(habitat);
        let n = p * N_PER_C / P_PER_C;
        let pools = &mut self.layers[habitat.index()].pools[c];
        pools[NIT] += n;
        pools[PHOS] += p;
        self.supplied[0] += n * geo.area[c];
        self.supplied[1] += p * geo.area[c];
    }

    /// Starlight reaching the surface of each cell from every star, all
    /// wavelengths, W m⁻² (daily mean on a spinning planet).
    fn surface_light(&mut self, env: &Environment, dt: f64) -> Vec<f64> {
        let planet = env.planet;
        let suns = planet.suns(env.start + dt / 2.0);
        if self.latitudes.len() != env.grid.cell_count() {
            self.latitudes = env
                .grid
                .cells()
                .map(|c| env.grid.position(c).latitude())
                .collect();
        }
        let latitudes = &self.latitudes;
        let slow = planet.rotation.tidally_locked
            || planet.solar_day_seconds().is_none_or(|d| d > 4.0 * DAY);
        let c = env.climate;
        env.grid
            .cells()
            .map(|cell| {
                let i = cell as usize;
                let pos = env.grid.position(cell);
                let top: f64 = suns
                    .iter()
                    .map(|sun| {
                        if slow {
                            instantaneous_insolation(sun, pos)
                        } else {
                            daily_mean_insolation(sun.flux, latitudes[i], sun.declination)
                        }
                    })
                    .sum();
                let mut light = top * 0.75 * (1.0 - 0.5 * c.cloud[i]);
                if env.terrain.is_ocean(cell) {
                    if c.is_ice_covered(cell) {
                        light *= 0.05;
                    }
                } else {
                    light *= snow_dims(c, i);
                }
                light
            })
            .collect()
    }

    /// Wetness each cell offers microbes, 0–1.
    fn wetness(env: &Environment) -> Vec<f64> {
        let c = env.climate;
        env.grid
            .cells()
            .map(|cell| {
                let i = cell as usize;
                if env.terrain.is_ocean(cell) {
                    1.0
                } else {
                    let open = c.land.lake_share[i];
                    let w = open + (1.0 - open) * c.land.ground_wetness(i);
                    if c.temperature[i] < 271.15 {
                        w * 0.05
                    } else {
                        w
                    }
                }
            })
            .collect()
    }

    /// Advances the biosphere by `dt` planet seconds, which stand for
    /// `geologic_years` of evolution. Returns the change to the atmosphere.
    pub fn step(
        &mut self,
        env: &Environment,
        dt: f64,
        geologic_years: f64,
        rates: &MutationRates,
    ) -> AtmosphereChange {
        let n = self.shapes.len();
        assert_eq!(n, env.grid.cell_count(), "biosphere and grid disagree");
        let climate = env.climate;
        let geo = climate.geometry();
        let planet = env.planet;
        let atm = &planet.atmosphere;
        let mpb = moles_per_bar(planet);
        let planet_area: f64 = geo.area.iter().sum();
        let air_oxygen = atm.o2 / O2_TODAY;
        let years = dt / YEAR;
        let ocean = env.terrain.ocean_mask();
        let ocean_area: f64 = (0..n).filter(|&i| ocean[i]).map(|i| geo.area[i]).sum();
        let light = self.surface_light(env, dt);
        let spectrum = planet.spectrum(env.start + dt / 2.0);
        self.light.clone_from(&light);
        let wet = Self::wetness(env);
        let mixed = self.params.mixed_layer;
        let tectonics = planet.terrain.tectonic_activity;

        // The overturning deep ocean trades nutrients with the surface,
        // returning what sank.
        if ocean_area > 0.0 {
            let volume = ocean_area * DEEP_DEPTH;
            let (cn, cp) = (self.deep_n / volume, self.deep_p / volume);
            let r = 1.0 - (-years * DEEP_DEPTH / self.params.overturn_years / mixed).exp();
            for (i, p) in self.layers[0].pools.iter_mut().enumerate() {
                if ocean[i] {
                    let dn = (cn * mixed - p[NIT]) * r;
                    let dp = (cp * mixed - p[PHOS]) * r;
                    p[NIT] += dn;
                    p[PHOS] += dp;
                    self.deep_n -= dn * geo.area[i];
                    self.deep_p -= dp * geo.area[i];
                }
            }
        }

        // --- Every cell: life, then abiotic chemistry ---------------------
        let scene = Scene {
            env,
            registry: &self.registry,
            rates,
            seed: self.seed,
            tick: self.steps,
            dt,
            geologic_years,
            light: &light,
            bands: spectrum.surface,
            estuaries: estuaries(env),
            mixed,
            air_oxygen,
            // What one m² may draw from the air in a step (guard: all
            // habitats together can't use up more than there is).
            co2_share: 0.5 * atm.co2 * mpb / planet_area,
            o2_share: 0.5 * atm.o2 * mpb / planet_area,
            co2_factor: atm.co2 / (atm.co2 + 5.0e-5),
            n2_factor: (atm.n2 / 0.78).min(2.0),
            // Harsh UV at the ground: what the stars send, less what the
            // ozone layer stops.
            uv: uv_exposure(air_oxygen) * spectrum.uv_relative,
            deep_oxic: 1.0 / (1.0 + air_oxygen / 0.05),
        };
        let shapes = &mut self.shapes;
        let [ground, marsh, mud, lake, depths] = &mut self.layers;
        let results: Vec<CellSum> = ground
            .split()
            .zip(marsh.split())
            .zip(mud.split())
            .zip(lake.split())
            .zip(depths.split())
            .zip(shapes.par_iter_mut())
            .enumerate()
            .with_min_len(PARALLEL_MIN / 4)
            .map(|(i, (((((a, b), c), d), e), shape))| scene.run_cell(i, shape, [a, b, c, d, e]))
            .collect();

        // --- Sum the fluxes in cell order (deterministic) ----------------
        let mut change = std::mem::take(&mut self.pending);
        let mut fixed = 0.0;
        let mut spawns = Vec::new();
        let covered = (self.steps + 1) as f64 * dt;
        let blend = dt / planet.year_seconds().min(covered).max(dt);
        for (i, r) in results.into_iter().enumerate() {
            let a = geo.area[i];
            change.co2 += r.change.co2 * a;
            change.o2 += r.change.o2 * a;
            change.ch4 += r.change.ch4 * a;
            change.n2 += r.change.n2 * a;
            self.deep_n += r.export_n * a;
            self.deep_p += r.export_p * a;
            self.buried_c += r.buried * a;
            for (all, new) in self.supplied.iter_mut().zip(r.supplied) {
                *all += new * a;
            }
            fixed += r.fixed * a;
            for (mean, now) in self.methane[i].iter_mut().zip(r.methane) {
                *mean += (now * planet.year_seconds() / dt - *mean) * blend;
            }
            for (h, s) in r.spawns {
                spawns.push((i, h, s));
            }
        }

        // --- New strains --------------------------------------------------
        let now = env.start + dt;
        for (i, h, s) in spawns {
            let parent = self.registry.get(s.parent).map(|r| r.serial);
            let id = self.registry.insert(s.genome, parent, now);
            let mut spot = self.layers[h.index()].spot(i);
            spot.found(&self.registry, id, s.biomass);
        }

        self.rivers(env, dt);
        self.mix_lakes(env, dt);
        self.disperse(geo, ocean, &wet, dt);

        // --- Air chemistry ------------------------------------------------
        let ch4_now = (atm.ch4 * mpb + change.ch4).max(0.0);
        let o2_now = (atm.o2 * mpb + change.o2).max(0.0);
        let lifetime = (CH4_LIFETIME / (air_oxygen + 1e-3).powf(0.7)).min(5_000.0);
        let burned = ch4_now * (1.0 - (-years / lifetime).exp());
        change.ch4 -= burned;
        change.co2 += burned;
        let o2_used = (2.0 * burned).min(0.5 * o2_now);
        change.o2 -= o2_used;
        let volcanic =
            (VOLCANIC_O2_SINK * tectonics * years).min(0.5 * (o2_now - o2_used).max(0.0));
        change.o2 -= volcanic;

        self.steps += 1;
        self.time = now;
        self.census(env.grid, geo, env.terrain);
        self.stats.productivity = fixed / years.max(1e-12);
        self.check_milestones(planet, &change, mpb);
        change
    }

    /// Runoff washes nutrients, organics and microbes out of the ground, and
    /// rivers carry them down. Lakes on the way take them in, and pass on what
    /// is in the water that leaves them; lakes without an outlet keep it all.
    fn rivers(&mut self, env: &Environment, dt: f64) {
        let climate = env.climate;
        let (geo, land) = (climate.geometry(), &climate.land);
        let drainage = climate.drainage();
        let reg = &self.registry;
        let [ground, marsh, _, lake, _] = &mut self.layers;
        let mut arriving = vec![Parcel::default(); self.shapes.len()];
        for &cell in &drainage.order {
            let i = cell as usize;
            let area = geo.area[i];
            let mut load = std::mem::take(&mut arriving[i]);
            let runoff = land.annual_runoff(i) * dt;
            if runoff > 0.0 {
                let washed = |holds: f64| 1.0 - (-runoff / holds).exp();
                let shares = |organics: f64, nitrogen: f64, phosphorus: f64| {
                    let mut s = [0.0; POOLS];
                    s[OM] = washed(organics);
                    s[NIT] = washed(nitrogen);
                    s[PHOS] = washed(phosphorus);
                    s
                };
                let cells = washed(HOLDS_MICROBES);
                let soil = shares(HOLDS_ORGANICS, HOLDS_NITROGEN, HOLDS_PHOSPHORUS);
                load.add(&ground.spot(i).give_up(&soil, cells), area);
                if self.shapes[i].marsh > 0.0 {
                    // Rain rinses out the brown water that stands in a marsh.
                    let water = MARSH_WATER * FRESH_WATER_DENSITY;
                    let rinse = shares(water, water, water);
                    load.add(&marsh.spot(i).give_up(&rinse, cells), area);
                }
            }
            let mut stays = false;
            if let Some(cells) = land.lake_cells(i) {
                let outflow = land.annual_discharge(i) * dt; // m³
                let outlet = cells[0] == cell;
                if self.shapes[i].lake > 0.0 {
                    lake.spot(i).take_in(reg, &load, 1.0 / area);
                    load = Parcel::default();
                } else {
                    // A dry bed at the end of its river keeps what comes.
                    stays = outlet && outflow <= 0.0;
                }
                if outlet && outflow > 0.0 {
                    let wet = |&&c: &&CellId| self.shapes[c as usize].lake > 0.0;
                    let surface: f64 = cells
                        .iter()
                        .filter(wet)
                        .map(|&c| {
                            let c = c as usize;
                            climate.lakes.top[c] * self.shapes[c].lake * geo.area[c]
                        })
                        .sum();
                    let leaves = 1.0 - (-outflow / surface.max(1e-9)).exp();
                    let mut shares = [0.0; POOLS];
                    for k in [OM, NIT, PHOS] {
                        shares[k] = leaves;
                    }
                    for &c in cells.iter().filter(wet) {
                        let c = c as usize;
                        load.add(&lake.spot(c).give_up(&shares, leaves), geo.area[c]);
                    }
                }
            }
            if load.is_empty() {
                continue;
            }
            load.crowd(RIVER_CREW);
            match drainage.receiver[i] {
                Some(r) if !stays => {
                    let r = r as usize;
                    if env.terrain.ocean_mask()[r] {
                        ground.spot(r).take_in(reg, &load, 1.0 / geo.area[r]);
                    } else {
                        arriving[r].add(&load, 1.0);
                    }
                }
                _ => ground.spot(i).take_in(reg, &load, 1.0 / area),
            }
        }
    }

    /// Currents mix each lake along its length, layer by layer.
    fn mix_lakes(&mut self, env: &Environment, dt: f64) {
        let climate = env.climate;
        let (geo, land) = (climate.geometry(), &climate.land);
        let reg = &self.registry;
        for i in 0..self.shapes.len() {
            if self.shapes[i].lake <= 0.0 {
                continue;
            }
            let outlet = |c: usize| land.lake_cells(c).map(|cells| cells[0]);
            for e in geo.edges(i) {
                let j = geo.neighbour[e];
                if j <= i || self.shapes[j].lake <= 0.0 || outlet(i) != outlet(j) {
                    continue;
                }
                let depths = |c: usize| {
                    let top = climate.lakes.top[c];
                    [top, (land.lake_depth(geo, c) - top).max(0.0)]
                };
                let (di, dj) = (depths(i), depths(j));
                let (si, sj) = (self.shapes[i], self.shapes[j]);
                for (h, k) in [(Habitat::Lake, 0), (Habitat::Depths, 1)] {
                    if si.share(h) <= 0.0 || sj.share(h) <= 0.0 {
                        continue;
                    }
                    // Water that trades places, m³.
                    let through = si.lake.min(sj.lake) * di[k].min(dj[k]);
                    let water = LAKE_CURRENTS * geo.conductance[e] * through * dt;
                    // Guard: at most a quarter of either side a step.
                    let part = |c: usize, depth: f64, lake: f64| {
                        (water / (depth * lake * geo.area[c])).min(0.25)
                    };
                    let (pi, pj) = (part(i, di[k], si.lake), part(j, dj[k], sj.lake));
                    let layer = &mut self.layers[h.index()];
                    let from_i = layer.spot(i).give_up(&[pi; POOLS], pi);
                    let from_j = layer.spot(j).give_up(&[pj; POOLS], pj);
                    let ratio = geo.area[i] / geo.area[j];
                    layer.spot(j).take_in(reg, &from_i, ratio);
                    layer.spot(i).take_in(reg, &from_j, 1.0 / ratio);
                }
            }
        }
    }

    /// Spreads microbes and dissolved pools between neighbouring cells
    /// (explicit diffusion in substeps, gathered per cell so it runs in
    /// parallel and conserves mass exactly).
    fn disperse(&mut self, geo: &Geometry, ocean: &[bool], wet: &[f64], dt: f64) {
        let n = self.shapes.len();
        // Per-edge rate (s⁻¹) for the cell that owns the edge.
        let mut strain_rate = vec![0.0; geo.neighbour.len()];
        let mut pool_rate = vec![0.0; geo.neighbour.len()];
        let mut fastest: f64 = 0.0;
        for c in 0..n {
            let mut total = 0.0;
            for e in geo.edges(c) {
                let j = geo.neighbour[e];
                let k = geo.conductance[e] / geo.area[c];
                let d = if ocean[c] && ocean[j] {
                    pool_rate[e] = self.params.ocean_dispersal * k;
                    self.params.ocean_dispersal
                } else {
                    self.params.land_dispersal * wet[c].min(wet[j])
                };
                strain_rate[e] = d * k;
                total += strain_rate[e];
            }
            fastest = fastest.max(total);
        }
        let mobility: Vec<f64> = (0..self.registry.capacity())
            .map(|id| {
                self.registry.get(id as StrainId).map_or(0.0, |r| {
                    let g = &r.genome;
                    ((1.0 + 2.0 * g.motility as f64) * (1.0 - 0.6 * g.adhesion as f64))
                        .min(MAX_MOBILITY)
                })
            })
            .collect();
        let most_mobile = mobility.iter().copied().fold(0.0, f64::max);
        let fastest_pool = (0..n)
            .map(|c| geo.edges(c).map(|e| pool_rate[e]).sum::<f64>())
            .fold(0.0, f64::max);
        // Explicit diffusion keeps everything positive while each cell sends
        // out less than half of itself per substep.
        let substeps = |rate: f64| ((rate * dt) / 0.5).ceil().max(1.0) as usize;

        let layer = &mut self.layers[0];
        let pool_steps = substeps(fastest_pool);
        let h = dt / pool_steps as f64;
        for _ in 0..pool_steps {
            let old = layer.pools.clone();
            let mix = |c: usize, p: &mut [f64; POOLS]| {
                if !ocean[c] {
                    return;
                }
                for e in geo.edges(c) {
                    let r = pool_rate[e] * h;
                    if r > 0.0 {
                        let j = geo.neighbour[e];
                        for k in 0..POOLS {
                            p[k] += r * (old[j][k] - old[c][k]);
                        }
                    }
                }
            };
            if n >= PARALLEL_MIN {
                layer
                    .pools
                    .par_iter_mut()
                    .enumerate()
                    .for_each(|(c, p)| mix(c, p));
            } else {
                layer
                    .pools
                    .iter_mut()
                    .enumerate()
                    .for_each(|(c, p)| mix(c, p));
            }
        }

        let registry = &self.registry;
        let strain_steps = substeps(fastest * most_mobile);
        let h = dt / strain_steps as f64;
        for _ in 0..strain_steps {
            let old_ids = layer.ids.clone();
            let old_bio = layer.bio.clone();
            let occupied: Vec<bool> = old_ids
                .chunks(SLOTS)
                .map(|s| s.iter().any(|&id| id != EMPTY))
                .collect();
            let gather =
                |c: usize, ids: &mut [StrainId], bio: &mut [f64], pool: &mut [f64; POOLS]| {
                    if !occupied[c]
                        && !geo
                            .edges(c)
                            .any(|e| strain_rate[e] > 0.0 && occupied[geo.neighbour[e]])
                    {
                        return;
                    }
                    let mut cand = [(EMPTY, 0.0f64); SLOTS * 7];
                    let mut count = 0;
                    let mut add = |id: StrainId, amount: f64| {
                        if count < cand.len() {
                            cand[count] = (id, amount);
                            count += 1;
                        }
                    };
                    let out_rate: f64 = geo.edges(c).map(|e| strain_rate[e]).sum::<f64>() * h;
                    for k in c * SLOTS..(c + 1) * SLOTS {
                        let id = old_ids[k];
                        if id != EMPTY {
                            add(id, old_bio[k] * (1.0 - out_rate * mobility[id as usize]));
                        }
                    }
                    for e in geo.edges(c) {
                        let r = strain_rate[e] * h;
                        if r <= 0.0 {
                            continue;
                        }
                        let j = geo.neighbour[e];
                        for k in j * SLOTS..(j + 1) * SLOTS {
                            let id = old_ids[k];
                            if id != EMPTY {
                                add(id, old_bio[k] * r * mobility[id as usize]);
                            }
                        }
                    }
                    // Merge entries of the same strain (in a fixed order, so the
                    // sums are deterministic).
                    let cand = &mut cand[..count];
                    cand.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
                    let mut merged = 0;
                    for k in 0..cand.len() {
                        if merged > 0 && cand[merged - 1].0 == cand[k].0 {
                            cand[merged - 1].1 += cand[k].1;
                        } else {
                            cand[merged] = cand[k];
                            merged += 1;
                        }
                    }
                    let cand = &mut cand[..merged];
                    // Keep the K largest. Residents squeezed out merge into their
                    // nearest relative; newcomers that find no room, or are too few
                    // to establish, die on arrival.
                    if cand.len() > SLOTS {
                        cand.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
                    }
                    let resident = |id: StrainId| old_ids[c * SLOTS..(c + 1) * SLOTS].contains(&id);
                    let mut kept = 0;
                    ids.fill(EMPTY);
                    bio.fill(0.0);
                    for &(id, amount) in cand.iter() {
                        let viable =
                            amount >= MIN_IMMIGRANT || (amount >= MIN_BIOMASS && resident(id));
                        if kept < SLOTS && viable {
                            ids[kept] = id;
                            bio[kept] = amount;
                            kept += 1;
                        } else if kept > 0 && amount >= MIN_BIOMASS && resident(id) {
                            let g = registry.genome(id);
                            let k = (0..kept)
                                .min_by(|&a, &b| {
                                    g.distance(registry.genome(ids[a]))
                                        .total_cmp(&g.distance(registry.genome(ids[b])))
                                        .then(a.cmp(&b))
                                })
                                .unwrap();
                            bio[k] += amount;
                        } else {
                            let a = amount.max(0.0);
                            pool[OM] += a;
                            pool[NIT] += a * N_PER_C;
                            pool[PHOS] += a * P_PER_C;
                        }
                    }
                };
            if n >= PARALLEL_MIN {
                layer
                    .ids
                    .par_chunks_mut(SLOTS)
                    .zip(layer.bio.par_chunks_mut(SLOTS))
                    .zip(layer.pools.par_iter_mut())
                    .enumerate()
                    .for_each(|(c, ((ids, bio), p))| gather(c, ids, bio, p));
            } else {
                layer
                    .ids
                    .chunks_mut(SLOTS)
                    .zip(layer.bio.chunks_mut(SLOTS))
                    .zip(layer.pools.iter_mut())
                    .enumerate()
                    .for_each(|(c, ((ids, bio), p))| gather(c, ids, bio, p));
            }
        }
    }

    /// Recounts every strain's biomass and range, frees extinct strains and
    /// refreshes the global stats.
    fn census(&mut self, grid: &GeodesicGrid, geo: &Geometry, terrain: &Terrain) {
        let mut totals = vec![(0.0, 0u32); self.registry.capacity()];
        let mut s = LifeStats {
            productivity: self.stats.productivity,
            buried: self.buried_c,
            ..Default::default()
        };
        let mut last = vec![u32::MAX; totals.len()];
        for c in grid.cells() {
            let i = c as usize;
            let a = geo.area[i];
            let mut cell_total = 0.0;
            for (h, layer) in self.layers.iter().enumerate() {
                // The sea comes first, and soil last.
                let slot = if h == 0 && !terrain.is_ocean(c) {
                    HABITATS
                } else {
                    h
                };
                for (id, b) in layer.strains(i) {
                    let m = b * a;
                    let total = &mut totals[id as usize];
                    total.0 += m;
                    // Count each cell once, however many habitats it lives in.
                    if std::mem::replace(&mut last[id as usize], c) != c {
                        total.1 += 1;
                    }
                    cell_total += m;
                    s.habitat_biomass[slot] += m;
                }
                s.organics += layer.pools[i][OM] * a;
                s.methane[slot] += self.methane[i][h] * a;
            }
            if cell_total > 0.0 {
                s.occupied_cells += 1;
            }
            s.biomass += cell_total;
            if terrain.is_ocean(c) {
                s.ocean_biomass += cell_total;
            } else {
                s.land_biomass += cell_total;
            }
        }
        self.registry.census(&totals);
        for (_, r) in self.registry.iter() {
            for m in Module::ALL {
                if r.genome.has(m) {
                    s.module_biomass[m.index()] += r.biomass;
                }
                if r.genome.efficiency(m) >= ESTABLISHED_EFFICIENCY {
                    s.module_established[m.index()] += r.biomass;
                }
            }
            if r.genome.complex {
                s.complex_biomass += r.biomass;
            }
        }
        s.strains = self.registry.len();
        self.stats = s;
    }

    fn record(&mut self, m: Milestone, time: f64) {
        if !self.reached.contains(&m) {
            self.reached.push(m);
            self.events.push(LifeEvent { time, milestone: m });
        }
    }

    fn check_milestones(&mut self, planet: &PlanetParams, change: &AtmosphereChange, mpb: f64) {
        let t = self.time;
        // Common: at least 10⁹ mol C and 0.5% of all life.
        let established = (1.0e9f64).max(0.005 * self.stats.biomass);
        for m in Module::ALL {
            // Fermentation is where life starts, not a milestone.
            if m != Module::Fermentation && self.stats.module_established[m.index()] >= established
            {
                self.record(Milestone::Metabolism(m), t);
            }
        }
        if self.stats.complex_biomass >= established {
            self.record(Milestone::ComplexCells, t);
        }
        if self.stats.land_biomass >= LAND_COLONISED {
            self.record(Milestone::LandColonised, t);
        }
        let o2 = planet.atmosphere.o2 + change.o2 / mpb;
        if self.has_reached(Milestone::LifeBegins) {
            if o2 >= 1e-3 * O2_TODAY {
                self.record(Milestone::OxygenAppears, t);
            }
            if o2 >= 0.1 * O2_TODAY {
                self.record(Milestone::OxygenRich, t);
            }
        }
        if self.has_reached(Milestone::LifeBegins) && self.stats.biomass <= 0.0 && !self.extinct {
            self.extinct = true;
            self.events.push(LifeEvent {
                time: t,
                milestone: Milestone::Extinction,
            });
        }
    }

    /// Details of one strain.
    pub fn strain(&self, id: StrainId) -> Option<&StrainRecord> {
        self.registry.get(id)
    }

    /// Keeps pools consistent after terraforming: water that became land
    /// loses its dissolved gases; new sea starts without them.
    pub fn terrain_changed(&mut self, terrain: &Terrain) {
        for (i, p) in self.layers[0].pools.iter_mut().enumerate() {
            if !terrain.ocean_mask()[i] {
                p[O2] = 0.0;
                p[RED] = 0.0;
                p[H2] = 0.0;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn moles_per_bar_matches_earth() {
        let earth = dirtbox_planet::Preset::EarthModern.params();
        let mol = moles_per_bar(&earth);
        // Earth's atmosphere holds ~1.8e20 mol in ~1 bar.
        assert!((mol / 1.78e20 - 1.0).abs() < 0.05, "{mol:e}");
    }
}
