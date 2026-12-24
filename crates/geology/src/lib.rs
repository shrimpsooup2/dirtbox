//! Geology (design §4.9): the planet's surface as the history of its plates.
//!
//! The lithosphere is a set of rigid plates carrying columns of rock. Each
//! step of [`Geology::advance`]:
//! 1. **Forces**: sinking slabs pull, ridges and plateaus push, the mantle
//!    drags and faults resist. The balance gives every plate's spin
//!    ([`plate`], [`physics`]).
//! 2. **Motion**: plates turn. Where two overlap, the denser one sinks (or
//!    continents pile up); where a gap opens, new ocean floor wells up
//!    ([`tectonics`]).
//! 3. **Heat**: lithosphere cools and thickens with age, the mantle warms
//!    under continents, plumes rise and melt through ([`mantle`]).
//! 4. **Isostasy** turns rock columns into heights, and the volume of water
//!    into a sea level.
//! 5. **Wear**: rivers, ice and waves strip rock and lay it down elsewhere
//!    ([`surface`]).
//! 6. **Break-up and welding**: a plate tears where the forces on it exceed
//!    its strength; plates that stop moving against each other become one.
//!
//! Nothing says where continents go, when they collide or whether plates
//! move at all. Rock and carbon are conserved between crust and mantle.
//! Times are in million years (Myr) of the geologic clock; everything else
//! is SI.

#![allow(clippy::needless_range_loop)]

pub mod deep;
pub mod events;
pub mod generate;
pub mod mantle;
pub mod physics;
pub mod plate;
pub mod rock;
pub mod surface;
pub mod tectonics;
pub mod tools;

use std::collections::{BTreeMap, VecDeque};

use rayon::prelude::*;

use dirtbox_core::Vec3;
use dirtbox_core::rng::derive_key;
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{PlanetParams, Terrain};

pub use events::{Event, EventKind};
pub use generate::GenerateOptions;
pub use mantle::{Mantle, Plume};
pub use physics::Physics;
pub use plate::{NONE, Plate, Rotation, Slab};
pub use rock::{Column, ROCKS, Rock};
pub use surface::Weather;

/// Random-stream domain of the geology.
pub(crate) const GEOLOGY_DOMAIN: u64 = 0x6E01;

/// Volcanic CO₂ of a planet as active as Earth, mol per year.
pub const EARTH_OUTGASSING: f64 = 6.0e12;

/// A column of crust and the lithosphere under it, riding on a plate.
#[derive(Clone, Debug)]
pub struct Parcel {
    /// Index of its plate in [`Geology::plates`].
    pub plate: u32,
    /// Its place in the plate's own frame.
    pub cell: CellId,
    pub column: Column,
    /// Thickness of the cold, stiff lithosphere, m.
    pub lid: f64,
    /// When this crust formed, Myr (negative: before the simulation began).
    pub formed: f64,
    /// Magma on its way up from a sinking slab, kg m⁻².
    pub magma: f64,
    /// Carbon from sunken limestone on its way up with the magma, mol m⁻².
    pub gas: f64,
}

/// What happens along the edge of a plate.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Boundary {
    /// Not at a plate boundary.
    #[default]
    None,
    /// Plates part: ridges and rifts.
    Divergent,
    /// Plates meet and one sinks: a trench on this side.
    Trench,
    /// The plate over a sinking one: volcanic arcs.
    Overriding,
    /// Continents press together.
    Collision,
    /// Plates slide past each other.
    Transform,
}

impl Boundary {
    pub fn label(self) -> &'static str {
        match self {
            Boundary::None => "Plate interior",
            Boundary::Divergent => "Spreading ridge or rift",
            Boundary::Trench => "Trench (sinking plate)",
            Boundary::Overriding => "Over a sinking plate",
            Boundary::Collision => "Continental collision",
            Boundary::Transform => "Sliding fault",
        }
    }
}

/// Geology seen from the world's fixed grid, refreshed after every step.
#[derive(Clone, Debug, Default)]
pub struct GeologyMap {
    /// Index of the parcel on top at each cell.
    pub parcel: Vec<u32>,
    /// Index of the plate at each cell.
    pub plate: Vec<u32>,
    pub boundary: Vec<Boundary>,
    /// Speed of the plates against each other at a boundary, m per year.
    pub boundary_speed: Vec<f64>,
    /// Heat flowing out through the ground, W m⁻².
    pub heat_flow: Vec<f64>,
    /// Rock added by volcanoes, m per year.
    pub volcanism: Vec<f64>,
    /// Volcanic CO₂, mol m⁻² per year.
    pub outgassing: Vec<f64>,
    /// Unreleased slip on the plate boundary here, m. Great earthquakes let
    /// it go.
    pub strain: Vec<f64>,
}

impl GeologyMap {
    fn new(cells: usize) -> Self {
        Self {
            parcel: vec![NONE; cells],
            plate: vec![NONE; cells],
            boundary: vec![Boundary::None; cells],
            boundary_speed: vec![0.0; cells],
            heat_flow: vec![0.0; cells],
            volcanism: vec![0.0; cells],
            outgassing: vec![0.0; cells],
            strain: vec![0.0; cells],
        }
    }
}

/// How each world cell sees the crust: which parcels it blends.
#[derive(Clone, Debug, Default)]
pub(crate) struct View {
    /// Up to three parcels of the top plate around the cell's centre, and
    /// their weights.
    pub nodes: Vec<[u32; 3]>,
    pub weights: Vec<[f64; 3]>,
    /// World cell under each parcel's centre.
    pub home: Vec<CellId>,
    /// Area of the parcels whose home is this cell and that are on top, m².
    pub home_area: Vec<f64>,
    /// Those parcels, as offsets per cell and one flat list.
    pub residents: (Vec<u32>, Vec<u32>),
}

/// Totals for display and tests.
#[derive(Clone, Copy, Debug, Default)]
pub struct GeologyStats {
    pub plates: usize,
    /// Share of the surface that is continental crust.
    pub continental_area: f64,
    /// Area-weighted mean speed of the plates, m per year.
    pub mean_speed: f64,
    pub max_speed: f64,
    /// New ocean floor, m² per year.
    pub spreading: f64,
    /// Ocean floor lost at trenches, m² per year.
    pub subduction: f64,
    /// Mean age of the ocean floor, Myr.
    pub ocean_age: f64,
    /// Volcanic CO₂, mol per year.
    pub outgassing: f64,
    /// Rock erupted and intruded: ridges, arcs, hotspots, m³ per year.
    pub ridge_magma: f64,
    pub arc_magma: f64,
    pub plume_magma: f64,
    /// Rock worn off the land, kg per year.
    pub eroded: f64,
    /// Volcanism relative to Earth's.
    pub activity: f64,
    /// Highest and lowest rock surface above sea level, m.
    pub highest: f64,
    pub lowest: f64,
}

#[derive(Clone)]
pub struct Geology {
    pub(crate) seed: u64,
    /// Steps taken, for random streams.
    pub(crate) tick: u64,
    /// Time since the geology began, Myr.
    pub time: f64,
    pub physics: Physics,
    pub mantle: Mantle,
    pub plates: Vec<Plate>,
    pub parcels: Vec<Parcel>,
    /// Sea surface above the free surface of the mantle, m.
    pub(crate) sea: f64,
    /// Liquid water on the surface, m³.
    pub water: f64,
    /// What the terrain calls zero, above the free surface of the mantle, m.
    pub(crate) datum: f64,
    pub(crate) next_plate: u32,
    /// How long each pair of plates has hardly moved, Myr, by plate ids.
    pub(crate) locked: BTreeMap<(u32, u32), f64>,
    pub(crate) since_split_check: f64,
    pub(crate) view: View,
    /// Height of each world cell's rock above the mantle's free surface with
    /// no water on it, m.
    pub(crate) dry: Vec<f64>,
    pub map: GeologyMap,
    pub stats: GeologyStats,
    /// Recent happenings, oldest first.
    pub events: VecDeque<Event>,
    /// Carbon in limestone, mol, made by weathering but not yet laid down.
    pub(crate) carbonate_due: f64,
    /// Erosion rate at each world cell, m per year.
    pub(crate) erosion: Vec<f64>,
    pub(crate) tally: Tally,
    /// Heat that slabs took from the upper mantle this step, per world cell, J.
    pub(crate) chill: Vec<f64>,
    /// Whether great earthquakes go in the event log (off while whole eras
    /// pass in seconds).
    pub quakes_logged: bool,
}

/// Flows added up over one step.
#[derive(Clone, Debug, Default)]
pub(crate) struct Tally {
    /// Volcanic rock per world cell, kg.
    pub volcanic: Vec<f64>,
    /// Volcanic carbon per world cell, mol.
    pub carbon: Vec<f64>,
    pub new_floor: f64,
    pub lost_floor: f64,
    pub ridge: f64,
    pub arc: f64,
    pub plume: f64,
    pub eroded: f64,
}

/// What an advance changed outside the geology.
#[derive(Clone, Copy, Debug, Default)]
pub struct GeologyReport {
    /// Volcanic CO₂ released, mol.
    pub outgassed: f64,
    /// Whether the shape of the ground changed.
    pub changed: bool,
}

impl Geology {
    pub(crate) fn empty(grid: &GeodesicGrid, planet: &PlanetParams, seed: u64, water: f64) -> Self {
        let n = grid.cell_count();
        let layer = water / planet.body.surface_area();
        let physics = Physics::new(planet, layer);
        let mantle = Mantle::new(grid, planet, &physics);
        Self {
            seed: derive_key(seed, &[GEOLOGY_DOMAIN]),
            tick: 0,
            time: 0.0,
            physics,
            mantle,
            plates: Vec::new(),
            parcels: Vec::new(),
            sea: 0.0,
            water,
            datum: 0.0,
            next_plate: 0,
            locked: BTreeMap::new(),
            since_split_check: 0.0,
            view: View::default(),
            dry: vec![0.0; n],
            map: GeologyMap::new(n),
            stats: GeologyStats::default(),
            events: VecDeque::new(),
            carbonate_due: 0.0,
            erosion: vec![0.0; n],
            tally: Tally::default(),
            chill: vec![0.0; n],
            quakes_logged: true,
        }
    }

    /// Advances the geology by `myr` million years, in steps short enough
    /// that no plate moves more than half a cell, and reshapes `terrain`.
    pub fn advance(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        weather: &Weather,
        myr: f64,
    ) -> GeologyReport {
        let mut report = GeologyReport::default();
        self.physics.vigour = planet.interior.vigour;
        self.physics.surface_temperature = weather.mean_temperature;
        let mut left = myr;
        while left > 1e-12 {
            let motion = self.solve_motion(grid);
            let dt = left.min(self.longest_step(grid));
            self.begin_tally(grid);
            self.tally_boundaries(&motion, dt);
            self.accumulate_strain(grid, &motion, dt);
            self.since_split_check += dt;
            if self.since_split_check >= tectonics::SPLIT_CHECK {
                self.since_split_check = 0.0;
                self.break_up(grid, &motion);
                self.mantle
                    .deep
                    .refresh_flow(grid, &self.physics, self.mantle.temperature);
            }
            self.move_plates(grid, dt);
            self.sink_and_collide(grid);
            self.fill_gaps(grid);
            self.settle_plates(grid);
            self.weld(grid, &motion, dt);
            self.look(grid);
            self.heat_and_melt(grid, planet, dt);
            self.creep(grid, dt);
            self.refresh_heights(grid);
            self.level_sea(grid, weather.ice_volume);
            terrain.reshape(grid, &self.heights(), self.sea - self.datum);
            self.wear(grid, terrain, weather, dt);
            self.refresh_heights(grid);
            self.level_sea(grid, weather.ice_volume);
            self.time += dt;
            self.tick += 1;
            left -= dt;
            report.outgassed += self.tally.carbon.iter().sum::<f64>();
            report.changed = true;
            self.finish_step(grid, dt);
        }
        if report.changed {
            self.publish(grid, planet, terrain);
        }
        report
    }

    /// Length of the next step, Myr: at most 2 Myr, and short enough that no
    /// plate moves further than half a cell.
    fn longest_step(&self, grid: &GeodesicGrid) -> f64 {
        let spacing = grid_spacing(grid);
        let fastest = self
            .parcels
            .iter()
            .map(|p| {
                let plate = &self.plates[p.plate as usize];
                let x = plate.rotation.apply(grid.position(p.cell));
                plate.spin.cross(x).length()
            })
            .fold(0.0, f64::max);
        (0.5 * spacing / fastest.max(1e-12)).min(2.0)
    }

    fn begin_tally(&mut self, grid: &GeodesicGrid) {
        let n = grid.cell_count();
        self.tally = Tally {
            volcanic: vec![0.0; n],
            carbon: vec![0.0; n],
            ..Tally::default()
        };
    }

    /// Turns the step's totals into rates per year.
    fn finish_step(&mut self, grid: &GeodesicGrid, dt: f64) {
        let per_year = 1.0 / (dt * 1e6);
        let t = &self.tally;
        let r2 = self.physics.radius * self.physics.radius;
        let basalt = rock::DENSITY[rock::BASALT];
        for c in grid.cells() {
            let i = c as usize;
            let area = grid.area(c) * r2;
            self.map.volcanism[i] = t.volcanic[i] / basalt / area * per_year;
            self.map.outgassing[i] = t.carbon[i] / area * per_year;
        }
        self.stats.outgassing = t.carbon.iter().sum::<f64>() * per_year;
        self.stats.spreading = t.new_floor * per_year;
        self.stats.subduction = t.lost_floor * per_year;
        self.stats.ridge_magma = t.ridge / basalt * per_year;
        self.stats.arc_magma = t.arc / rock::DENSITY[rock::GRANITE] * per_year;
        self.stats.plume_magma = t.plume / basalt * per_year;
        self.stats.eroded = t.eroded * per_year;
    }

    /// Rock-surface heights on the terrain's scale, m.
    pub(crate) fn heights(&self) -> Vec<f64> {
        self.dry
            .iter()
            .map(|&d| self.physics.wet_height(d, self.sea) - self.datum)
            .collect()
    }

    /// Finds which parcels lie under each world cell (after plates moved).
    pub(crate) fn look(&mut self, grid: &GeodesicGrid) {
        let n = grid.cell_count();
        let plates = &self.plates;
        let parcels = &self.parcels;
        let physics = &self.physics;
        let temperature = self.mantle.temperature;
        let inverse: Vec<Rotation> = plates.iter().map(|p| p.rotation.inverse()).collect();
        let found: Vec<(u32, [u32; 3], [f64; 3])> = (0..n as CellId)
            .into_par_iter()
            .map(|c| {
                let x = grid.position(c);
                let mut top: Option<(f64, u32, CellId, Vec3)> = None;
                for (pi, plate) in plates.iter().enumerate() {
                    let y = inverse[pi].apply(x);
                    if !plate.may_cover(y) {
                        continue;
                    }
                    let k = grid.locate(y);
                    if let Some(a) = plate.parcel_at(k) {
                        let parcel = &parcels[a as usize];
                        let float = physics.dry_height(&parcel.column, parcel.lid, temperature);
                        if top.is_none_or(|t| float > t.0) {
                            top = Some((float, a, k, y));
                        }
                    }
                }
                match top {
                    Some((_, a, k, y)) => {
                        let plate = &plates[parcels[a as usize].plate as usize];
                        let (nodes, weights) = blend(grid, plate, a, k, y);
                        (a, nodes, weights)
                    }
                    None => (NONE, [NONE; 3], [0.0; 3]),
                }
            })
            .collect();
        let mut owner: Vec<u32> = found.iter().map(|f| f.0).collect();
        self.view.nodes = found.iter().map(|f| f.1).collect();
        self.view.weights = found.iter().map(|f| f.2).collect();
        // Hairline cracks between plates show the crust beside them.
        let mut missing: Vec<usize> = (0..n).filter(|&i| owner[i] == NONE).collect();
        while !missing.is_empty() {
            let before = missing.len();
            let filled: Vec<(usize, u32)> = missing
                .iter()
                .filter_map(|&i| {
                    grid.neighbours(i as CellId)
                        .iter()
                        .map(|&nb| owner[nb as usize])
                        .filter(|&o| o != NONE)
                        .min()
                        .map(|o| (i, o))
                })
                .collect();
            for (i, o) in filled {
                owner[i] = o;
                self.view.nodes[i] = [o; 3];
                self.view.weights[i] = [1.0, 0.0, 0.0];
            }
            missing.retain(|&i| owner[i] == NONE);
            if missing.len() == before {
                break;
            }
        }
        self.map.plate = owner
            .iter()
            .map(|&o| {
                if o == NONE {
                    NONE
                } else {
                    parcels[o as usize].plate
                }
            })
            .collect();
        let home: Vec<CellId> = parcels
            .par_iter()
            .map(|p| {
                let x = plates[p.plate as usize]
                    .rotation
                    .apply(grid.position(p.cell));
                grid.locate(x)
            })
            .collect();
        let r2 = self.physics.radius * self.physics.radius;
        let mut home_area = vec![0.0; n];
        for (a, &c) in home.iter().enumerate() {
            if self.map.plate[c as usize] == parcels[a].plate {
                home_area[c as usize] += grid.area(parcels[a].cell) * r2;
            }
        }
        let on_top = |a: usize| self.map.plate[home[a] as usize] == parcels[a].plate;
        let mut offsets = vec![0u32; n + 1];
        for a in (0..parcels.len()).filter(|&a| on_top(a)) {
            offsets[home[a] as usize + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut next = offsets.clone();
        let mut list = vec![NONE; offsets[n] as usize];
        for a in (0..parcels.len()).filter(|&a| on_top(a)) {
            let slot = &mut next[home[a] as usize];
            list[*slot as usize] = a as u32;
            *slot += 1;
        }
        self.view.residents = (offsets, list);
        self.view.home = home;
        self.view.home_area = home_area;
        self.map.parcel = owner;
    }

    /// Height of a parcel's rock with no water on it, including the lift of
    /// warm mantle, m.
    pub(crate) fn parcel_height(&self, a: usize) -> f64 {
        let p = &self.parcels[a];
        let warmth = self.mantle.warmth[self.view.home[a] as usize];
        self.physics
            .dry_height(&p.column, p.lid, self.mantle.temperature)
            + self.mantle.lift(warmth)
    }

    /// Recomputes the height of every world cell from the parcels under it.
    pub(crate) fn refresh_heights(&mut self, grid: &GeodesicGrid) {
        let mut heights: Vec<f64> = (0..self.parcels.len())
            .into_par_iter()
            .map(|a| self.parcel_height(a))
            .collect();
        for (a, sag) in self.trench_sag(grid) {
            heights[a] -= sag;
        }
        let view = &self.view;
        self.dry = view
            .nodes
            .par_iter()
            .zip(view.weights.par_iter())
            .map(|(nodes, weights)| {
                nodes
                    .iter()
                    .zip(weights)
                    .filter(|(_, w)| **w > 0.0)
                    .map(|(&a, &w)| heights[a as usize] * w)
                    .sum()
            })
            .collect();
    }

    /// Finds the sea level that holds all the water, m above the free surface
    /// of the mantle. The sea presses the sea floor down (hydro-isostasy).
    pub(crate) fn level_sea(&mut self, grid: &GeodesicGrid, ice_volume: f64) {
        self.sea = surface::sea_level_for(
            grid,
            &self.physics,
            &self.dry,
            (self.water - ice_volume).max(0.0),
            self.sea,
        );
    }

    /// Carries the results to the terrain the rest of the world uses.
    pub(crate) fn publish(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
    ) {
        terrain.reshape(grid, &self.heights(), self.sea - self.datum);
        let spacing = grid_spacing(grid) * self.physics.radius;
        let crust = self.physics.ridge_crust(self.mantle.temperature);
        // Magma of a ridge opening at 5 cm a year through one cell.
        let ridge_cell = 0.05 / spacing * crust;
        for c in grid.cells() {
            let i = c as usize;
            let a = self.map.parcel[i];
            terrain.vents[i] = if terrain.is_ocean(c) {
                self.vent_strength(i, ridge_cell)
            } else {
                0.0
            };
            if a != NONE {
                terrain.weatherability[i] = self.parcels[a as usize].column.weatherability();
            }
            terrain.erosion[i] = self.erosion[i];
        }
        self.summarise(grid, planet, terrain);
    }

    /// Hot springs on the sea floor, relative to a ridge opening at 5 cm a
    /// year: strongest at ridges, weaker over arcs and hotspots.
    fn vent_strength(&self, i: usize, ridge_cell: f64) -> f64 {
        let ridge = if self.map.boundary[i] == Boundary::Divergent {
            // Half of the spreading happens in each of the two cells that
            // meet at the ridge.
            self.map.boundary_speed[i] / 0.05
        } else {
            0.0
        };
        let volcanoes = 0.3 * self.map.volcanism[i] / ridge_cell;
        (ridge + volcanoes).min(1.5)
    }

    fn summarise(&mut self, grid: &GeodesicGrid, planet: &PlanetParams, terrain: &Terrain) {
        let mut s = GeologyStats {
            plates: self.plates.len(),
            outgassing: self.stats.outgassing,
            spreading: self.stats.spreading,
            subduction: self.stats.subduction,
            ridge_magma: self.stats.ridge_magma,
            arc_magma: self.stats.arc_magma,
            plume_magma: self.stats.plume_magma,
            eroded: self.stats.eroded,
            highest: f64::MIN,
            lowest: f64::MAX,
            ..Default::default()
        };
        let mut ocean_area = 0.0;
        let mut total = 0.0;
        for c in grid.cells() {
            let i = c as usize;
            let area = grid.area(c);
            total += area;
            let h = terrain.height_above_sea(c);
            s.highest = s.highest.max(h);
            s.lowest = s.lowest.min(h);
            let a = self.map.parcel[i];
            if a == NONE {
                continue;
            }
            let p = &self.parcels[a as usize];
            let speed = self.speed_at(p.plate as usize, grid.position(c));
            s.mean_speed += speed * area;
            s.max_speed = s.max_speed.max(speed);
            if p.column.is_continental() {
                s.continental_area += area;
            } else {
                s.ocean_age += (self.time - p.formed) * area;
                ocean_area += area;
            }
        }
        s.mean_speed /= total;
        s.continental_area /= total;
        if ocean_area > 0.0 {
            s.ocean_age /= ocean_area;
        }
        s.activity = planet
            .interior
            .activity_override
            .unwrap_or(s.outgassing / EARTH_OUTGASSING);
        self.stats = s;
    }

    /// Speed of a plate at a point of the world, m per year.
    pub fn speed_at(&self, plate: usize, x: Vec3) -> f64 {
        self.velocity_at(plate, x).length()
    }

    /// Velocity of a plate at a point of the world, m per year.
    pub fn velocity_at(&self, plate: usize, x: Vec3) -> Vec3 {
        self.plates[plate].spin.cross(x) * (self.physics.radius * 1e-6)
    }

    /// The parcel on top at a world cell.
    pub fn parcel_at(&self, cell: CellId) -> Option<&Parcel> {
        let a = self.map.parcel[cell as usize];
        (a != NONE).then(|| &self.parcels[a as usize])
    }

    /// Age of the crust at a world cell, Myr.
    pub fn age_at(&self, cell: CellId) -> f64 {
        self.parcel_at(cell).map_or(0.0, |p| self.time - p.formed)
    }

    /// Total mass of silicate crust and magma, kg. Together with
    /// `mantle.rock` it never changes.
    pub fn crust_mass(&self, grid: &GeodesicGrid) -> f64 {
        let r2 = self.physics.radius * self.physics.radius;
        self.parcels
            .iter()
            .map(|p| (p.column.silicate_mass() + p.magma) * grid.area(p.cell) * r2)
            .sum()
    }

    /// Carbon in the crust's limestone, mol.
    pub fn crust_carbon(&self, grid: &GeodesicGrid) -> f64 {
        let r2 = self.physics.radius * self.physics.radius;
        self.parcels
            .iter()
            .map(|p| {
                (p.column.0[rock::CARBONATE] / rock::CARBONATE_PER_MOL + p.gas)
                    * grid.area(p.cell)
                    * r2
            })
            .sum::<f64>()
            + self.carbonate_due
    }

    /// Hands over CO₂ that weathering took from the air, mol, to be laid down
    /// as limestone.
    pub fn take_carbon(&mut self, mol: f64) {
        self.carbonate_due += mol;
    }

    /// Feeds every number that decides the future into a hash.
    pub fn hash_words(&self, write: &mut dyn FnMut(u64)) {
        let mut f = |x: f64| write(x.to_bits());
        f(self.time);
        f(self.sea);
        f(self.water);
        f(self.datum);
        f(self.mantle.temperature);
        f(self.mantle.rock);
        f(self.mantle.carbon);
        f(self.carbonate_due);
        for p in &self.plates {
            for x in [p.rotation.w, p.rotation.v.x, p.rotation.v.y, p.rotation.v.z] {
                f(x);
            }
            f(p.slabs.iter().map(|s| s.weight).sum());
        }
        for p in &self.parcels {
            f(p.plate as f64 * 1e6 + p.cell as f64);
            p.column.0.iter().for_each(|&m| f(m));
            f(p.lid);
            f(p.formed);
            f(p.magma);
            f(p.gas);
        }
        for &w in &self.mantle.warmth {
            f(w);
        }
        f(self.mantle.deep.weight());
        for v in &self.mantle.deep.flow {
            f(v.x + 2.0 * v.y + 4.0 * v.z);
        }
    }
}

/// Typical distance between neighbouring cell centres, radians.
pub fn grid_spacing(grid: &GeodesicGrid) -> f64 {
    // Hexagons of area A have centres √(2A/√3) apart.
    let area = 4.0 * std::f64::consts::PI / grid.cell_count() as f64;
    (2.0 * area / 3f64.sqrt()).sqrt()
}

/// The three cells whose centres surround a point and its barycentric weights
/// among them. `k` is the cell the point lies in and comes first.
pub(crate) fn corners_around(grid: &GeodesicGrid, k: CellId, y: Vec3) -> ([CellId; 3], [f64; 3]) {
    let a = grid.position(k);
    let nbs = grid.neighbours(k);
    for j in 0..nbs.len() {
        let (bi, ci) = (nbs[j], nbs[(j + 1) % nbs.len()]);
        let (b, c) = (grid.position(bi), grid.position(ci));
        let w = [y.dot(b.cross(c)), y.dot(c.cross(a)), y.dot(a.cross(b))];
        if w.iter().all(|&x| x >= -1e-12) {
            let w = w.map(|x| x.max(0.0));
            let sum: f64 = w.iter().sum();
            if sum > 0.0 {
                return ([k, bi, ci], w.map(|x| x / sum));
            }
        }
    }
    ([k; 3], [1.0, 0.0, 0.0])
}

/// The parcels around a point of a plate's frame and their barycentric
/// weights. Empty corners pass their weight to the others.
fn blend(
    grid: &GeodesicGrid,
    plate: &Plate,
    nearest: u32,
    k: CellId,
    y: Vec3,
) -> ([u32; 3], [f64; 3]) {
    let (cells, mut weights) = corners_around(grid, k, y);
    let mut nodes = [nearest, NONE, NONE];
    for s in 1..3 {
        match plate.parcel_at(cells[s]) {
            Some(q) => nodes[s] = q,
            None => weights[s] = 0.0,
        }
    }
    let sum: f64 = weights.iter().sum();
    if sum > 0.0 {
        (nodes, weights.map(|x| x / sum))
    } else {
        ([nearest; 3], [1.0, 0.0, 0.0])
    }
}
