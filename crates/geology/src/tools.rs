//! What the player can do to the rock: reshape the ground, move the sea,
//! push and tear plates, start hotspots and eruptions. Also moves a geology
//! onto a finer grid.

use std::collections::{BTreeMap, VecDeque};

use dirtbox_core::Vec3;
use dirtbox_grid::{CellId, GeodesicGrid, east_north_at};
use dirtbox_planet::{PlanetParams, Terrain, terrain::cells_within};

use crate::events::EventKind;
use crate::physics::MANTLE_DENSITY;
use crate::rock::{BASALT, CARBONATE, CARBONATE_PER_MOL, Column, DENSITY, GRANITE};
use crate::tectonics::ARC_CARBON;
use crate::{Geology, GeologyMap, Mantle, NONE, Parcel, Physics, Plate, Tally, View, blend};

/// Pull of the player's nudge per metre of plate width, N m⁻¹: that of a
/// strong slab.
pub(crate) const NUDGE_FORCE: f64 = 1.0e13;
/// Crust the terraforming brush always leaves in place, m.
const LEAST_CRUST: f64 = 3_000.0;
/// Smallest piece the player can tear off, as a share of the surface.
const LEAST_PIECE: f64 = 0.004;

impl Geology {
    /// Alters the crust until it stands as high as `terrain` says, after the
    /// player has reshaped the ground. The rock comes from (or goes to) the
    /// mantle, and the sea keeps its level.
    pub fn match_terrain(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        ice_volume: f64,
    ) {
        let before = self.crust_mass(grid);
        self.sea = terrain.sea_level() + self.datum;
        let target: Vec<f64> = terrain
            .elevation
            .iter()
            .map(|&e| self.physics.unload(e + self.datum, self.sea))
            .collect();
        for _ in 0..16 {
            self.refresh_heights(grid);
            let miss: Vec<f64> = target.iter().zip(&self.dry).map(|(t, d)| t - d).collect();
            if miss.iter().all(|m| m.abs() < 1.0) {
                break;
            }
            for a in 0..self.parcels.len() {
                let c = self.view.home[a] as usize;
                // Crust hidden beneath another plate stays as it is.
                if self.map.plate[c] != self.parcels[a].plate || miss[c].abs() < 1.0 {
                    continue;
                }
                let area = grid.area(self.parcels[a].cell) * self.physics.radius.powi(2);
                let column = &mut self.parcels[a].column;
                if miss[c] > 0.0 {
                    let rock = if column.is_continental() || target[c] > self.sea {
                        GRANITE
                    } else {
                        BASALT
                    };
                    column.0[rock] += miss[c] / (1.0 / DENSITY[rock] - 1.0 / MANTLE_DENSITY);
                } else {
                    let e = column.exposure();
                    let lift: f64 = (0..e.len())
                        .map(|r| e[r] * (1.0 / DENSITY[r] - 1.0 / MANTLE_DENSITY))
                        .sum();
                    let spare = 1.0 - LEAST_CRUST / column.thickness().max(LEAST_CRUST);
                    let off = column.strip((-miss[c] / lift).min(spare * column.mass()));
                    self.carbonate_due += off.0[CARBONATE] / CARBONATE_PER_MOL * area;
                }
            }
        }
        self.mantle.rock -= self.crust_mass(grid) - before;
        self.refresh_heights(grid);
        self.fill_to(grid, planet, terrain, ice_volume);
    }

    /// Counts ice sheets that a new world starts with (m³ of water) as water
    /// beyond what fills its seas: if they melt, the sea rises.
    pub fn count_ice(&mut self, ice_volume: f64) {
        self.water += ice_volume;
    }

    /// Adds or removes water until the sea stands at `level` on the terrain's
    /// scale. Its weight presses the sea floor down (or lets it rise).
    pub fn set_sea_level(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        level: f64,
        ice_volume: f64,
    ) {
        self.sea = level + self.datum;
        self.fill_to(grid, planet, terrain, ice_volume);
    }

    fn fill_to(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        ice_volume: f64,
    ) {
        self.water = self.water_for(grid, self.sea) + ice_volume;
        self.refresh_physics(planet);
        self.publish(grid, planet, terrain);
    }

    fn refresh_physics(&mut self, planet: &PlanetParams) {
        let surface = self.physics.surface_temperature;
        self.physics = Physics::new(planet, self.water / planet.body.surface_area());
        self.physics.surface_temperature = surface;
    }

    /// Follows changes to the planet: its size, its age and what heats it.
    pub fn set_planet(&mut self, grid: &GeodesicGrid, old: &PlanetParams, new: &PlanetParams) {
        self.water *= new.body.surface_area() / old.body.surface_area();
        self.refresh_physics(new);
        if (old.interior.age, old.interior.radiogenic)
            != (new.interior.age, new.interior.radiogenic)
        {
            let fresh = Mantle::new(grid, new, &self.physics);
            self.mantle.temperature = fresh.temperature;
            self.mantle.age = fresh.age;
            self.mantle.radiogenic = fresh.radiogenic;
        }
    }

    /// Drags the plate at `cell` along `bearing` (radians clockwise from
    /// north) for `myr` million years, as a strong slab would.
    pub fn nudge(&mut self, grid: &GeodesicGrid, cell: CellId, bearing: f64, myr: f64) {
        let Some(p) = self.parcel_at(cell).map(|p| p.plate as usize) else {
            return;
        };
        let x = grid.position(cell);
        let radius = self.physics.radius;
        let width = self.plates[p].area.sqrt() * radius;
        self.plates[p].nudge = x.cross(heading(x, bearing)) * (NUDGE_FORCE * width * radius);
        self.plates[p].nudge_until = self.time + myr;
    }

    /// Tears the plate at `cell` in two along `bearing` and pulls the halves
    /// apart for `myr` million years. Returns whether both pieces were large
    /// enough.
    pub fn split_plate(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        cell: CellId,
        bearing: f64,
        myr: f64,
    ) -> bool {
        let Some(p) = self.parcel_at(cell).map(|p| p.plate as usize) else {
            return false;
        };
        let x = grid.position(cell);
        let across = x.cross(heading(x, bearing)).normalized();
        let turn = self.plates[p].rotation;
        let (mut side, mut share) = (Vec::new(), 0.0);
        for (a, parcel) in self.parcels.iter().enumerate() {
            let y = turn.apply(grid.position(parcel.cell));
            if parcel.plate as usize == p && y.dot(across) > 0.0 {
                side.push(a as u32);
                share += grid.area(parcel.cell);
            }
        }
        let least = LEAST_PIECE * 4.0 * std::f64::consts::PI;
        if share < least || self.plates[p].area - share < least {
            return false;
        }
        self.split(grid, p, &side, 1.0);
        let q = self.plates.len() - 1;
        let radius = self.physics.radius;
        for (plate, way) in [(p, -1.0), (q, 1.0)] {
            let width = self.plates[plate].area.sqrt() * radius;
            self.plates[plate].nudge = x.cross(across) * (way * NUDGE_FORCE * width * radius);
            self.plates[plate].nudge_until = self.time + myr;
        }
        self.look(grid);
        self.solve_motion(grid);
        self.publish(grid, planet, terrain);
        true
    }

    /// Starts a hotspot of `strength` (1 = middling) that lasts `myr`.
    pub fn add_hotspot(&mut self, grid: &GeodesicGrid, cell: CellId, strength: f64, myr: f64) {
        self.mantle
            .add_plume(grid.position(cell), strength, 0.0, self.time, myr);
    }

    /// Brings up a plume head that floods the region with `volume` km³ of
    /// lava over about a million years, and leaves a hotspot behind.
    pub fn flood_basalt(&mut self, grid: &GeodesicGrid, cell: CellId, volume: f64) {
        let head = volume * 1e9 * DENSITY[BASALT];
        self.mantle
            .add_plume(grid.position(cell), 1.0, head, self.time, 60.0);
        self.log(EventKind::FloodBasalt, cell, volume);
    }

    /// Erupts `volume` km³ of magma at once. Returns the CO₂ let out, mol,
    /// which the caller puts in the air.
    pub fn supervolcano(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        cell: CellId,
        volume: f64,
    ) -> f64 {
        let mass = volume * 1e9 * DENSITY[GRANITE];
        let mut cells = cells_within(grid, grid.position(cell), 150e3 / self.physics.radius);
        if cells.is_empty() {
            cells.push(cell);
        }
        let area: f64 = cells.iter().map(|&c| grid.area(c)).sum();
        for c in cells {
            let mut rock = Column::default();
            rock.0[GRANITE] = mass * grid.area(c) / area;
            self.lay_down(grid, c, &rock);
        }
        self.mantle.rock -= mass;
        self.log(EventKind::Supervolcano, cell, volume);
        self.refresh_heights(grid);
        self.publish(grid, planet, terrain);
        mass * ARC_CARBON
    }

    /// The same geology on a finer grid. Crust is interpolated within each
    /// plate, so edges between plates stay sharp.
    pub(crate) fn refined(&self, coarse: &GeodesicGrid, fine: &GeodesicGrid) -> Geology {
        let n = fine.cell_count();
        let mut parcels = Vec::with_capacity(n);
        let mut plates = Vec::with_capacity(self.plates.len());
        for (pi, plate) in self.plates.iter().enumerate() {
            let mut new = Plate {
                raster: vec![NONE; n],
                sank: vec![f32::NEG_INFINITY; n],
                ..plate.clone()
            };
            for k in fine.cells() {
                let y = fine.position(k);
                let near = coarse.locate(y);
                new.sank[k as usize] = plate.sank[near as usize];
                let Some(a) = plate.parcel_at(near) else {
                    continue;
                };
                let (nodes, weights) = blend(coarse, plate, a, near, y);
                let mut p = Parcel {
                    plate: pi as u32,
                    cell: k,
                    column: Column::default(),
                    lid: 0.0,
                    magma: 0.0,
                    gas: 0.0,
                    formed: self.parcels[a as usize].formed,
                };
                for (&b, &w) in nodes.iter().zip(&weights) {
                    if w > 0.0 {
                        let q = &self.parcels[b as usize];
                        p.column.add(&q.column, w);
                        p.lid += q.lid * w;
                        p.magma += q.magma * w;
                        p.gas += q.gas * w;
                    }
                }
                new.raster[k as usize] = parcels.len() as u32;
                parcels.push(p);
            }
            plates.push(new);
        }
        let mut mantle = self.mantle.clone();
        mantle.warmth = fine
            .cells()
            .map(|c| self.mantle.warmth[coarse.locate(fine.position(c)) as usize])
            .collect();
        mantle
            .deep
            .refresh_flow(fine, &self.physics, mantle.temperature);
        let mut g = Geology {
            seed: self.seed,
            tick: self.tick,
            time: self.time,
            physics: self.physics.clone(),
            mantle,
            plates,
            parcels,
            sea: self.sea,
            water: self.water,
            datum: self.datum,
            next_plate: self.next_plate,
            locked: BTreeMap::clone(&self.locked),
            since_split_check: self.since_split_check,
            view: View::default(),
            dry: vec![0.0; n],
            map: GeologyMap::new(n),
            stats: self.stats,
            events: VecDeque::new(),
            carbonate_due: self.carbonate_due,
            erosion: vec![0.0; n],
            tally: Tally::default(),
            chill: vec![0.0; n],
            quakes_logged: self.quakes_logged,
        };
        g.settle_plates(fine);
        g.fill_gaps(fine);
        g.look(fine);
        g.refresh_heights(fine);
        g.level_sea(fine, 0.0);
        g
    }
}

/// Unit tangent at `x` pointing along `bearing`, radians clockwise from north.
fn heading(x: Vec3, bearing: f64) -> Vec3 {
    let (e, n) = east_north_at(x);
    n * bearing.cos() + e * bearing.sin()
}
