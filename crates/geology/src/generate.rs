//! Making worlds: a few hundred million years of plate tectonics from a
//! scatter of old continents, or crust to match an existing landscape.

use dirtbox_core::rng::derive_key;
use dirtbox_core::{Rng, Vec3};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::noise::Noise3;
use dirtbox_planet::{PlanetParams, Terrain};

use crate::plate::{NONE, Plate, Slab};
use crate::rock::{BASALT, Column, DENSITY};
use crate::surface::Weather;
use crate::{GEOLOGY_DOMAIN, Geology, Parcel};

/// Speed at which trenches took in plates before the history begins, m s⁻¹
/// (5 cm a year).
const PAST_SPEED: f64 = 1.6e-9;
/// Subdivision of the grid on which most of a world's history runs.
const COARSE: u32 = 32;

/// How to grow a world.
#[derive(Clone, Debug, PartialEq)]
pub struct GenerateOptions {
    /// Length of the tectonic history, Myr.
    pub history: f64,
    /// Plates at the start (scaled by the planet's size).
    pub plates: u32,
}

impl GenerateOptions {
    /// A history long enough to forget the starting landscape: as long as
    /// the planet takes to give off the heat Earth gives off in 400 Myr. The
    /// hot young Earth turned its crust over several times faster.
    pub fn for_planet(planet: &PlanetParams) -> Self {
        let water = planet.terrain.ocean_fraction * 3_700.0;
        let physics = crate::Physics::new(planet, water);
        let mantle = crate::Mantle::new(&GeodesicGrid::new(1), planet, &physics);
        let usual = Self::default();
        let pace = physics.relative_viscosity(mantle.temperature).cbrt();
        Self {
            history: (usual.history * pace / 10.0).round() * 10.0,
            ..usual
        }
    }
}

impl Default for GenerateOptions {
    fn default() -> Self {
        Self {
            history: 400.0,
            plates: 12,
        }
    }
}

impl Geology {
    /// Grows a world: scattered old continents on a cooling mantle, then
    /// `options.history` Myr of plate tectonics and erosion. Near the end
    /// the planet gets the water that covers the requested share of it.
    ///
    /// Plates and mountain belts are far wider than a cell of a fine grid,
    /// so most of the history runs on a coarser one, and only the last part,
    /// in which rivers carve the detail, on `grid` itself.
    /// `progress` reports 0–1.
    pub fn generate(
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        seed: u64,
        options: &GenerateOptions,
        progress: &mut dyn FnMut(f64),
    ) -> (Geology, Terrain) {
        let ocean = planet.terrain.ocean_fraction;
        let fine = (grid.subdivision() as f64 / COARSE as f64).max(1.0);
        // The last stretch runs with the final amount of water, so that
        // rivers have worked on the coasts the world will have.
        let last = (0.1 * options.history).min(40.0) / fine;
        let early = options.history - last;
        let coarse = (fine > 1.0).then(|| GeodesicGrid::new(COARSE));
        let first = coarse.as_ref().unwrap_or(grid);
        let mut geology = Geology::start(first, planet, seed, options);
        geology.quakes_logged = false;
        let share = if fine > 1.0 { 0.6 } else { 0.9 };
        let mut terrain = geology.pass_time(first, planet, early, &mut |f| progress(share * f));
        geology.fill_ocean(first, planet, &mut terrain, ocean);
        if let Some(coarse) = &coarse {
            geology = geology.refined(coarse, grid);
        }
        let mut terrain = geology.pass_time(grid, planet, last, &mut |f| {
            progress(share + (1.0 - share) * f)
        });
        geology.fill_ocean(grid, planet, &mut terrain, ocean);
        geology.quakes_logged = true;
        (geology, terrain)
    }

    /// Lets `myr` pass under mild, even weather. Returns the ground it makes.
    fn pass_time(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        myr: f64,
        progress: &mut dyn FnMut(f64),
    ) -> Terrain {
        let mut terrain = Terrain::from_elevation(grid, self.heights(), self.sea - self.datum);
        let weather = Weather::uniform(grid.cell_count(), planet.terrain.ocean_fraction);
        let chunk: f64 = 5.0;
        let mut done = 0.0;
        while done < myr {
            let step = chunk.min(myr - done);
            self.advance_closed(grid, planet, &mut terrain, &weather, step);
            done += step;
            progress((done / myr).min(1.0));
        }
        terrain
    }

    /// Advances with weathering in step with volcanoes: the CO₂ they breathe
    /// out settles as limestone, leaving the air unchanged. Used where no
    /// climate runs.
    pub fn advance_closed(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        weather: &Weather,
        myr: f64,
    ) {
        let report = self.advance(grid, planet, terrain, weather, myr);
        self.mantle.carbon -= report.outgassed;
        self.take_carbon(report.outgassed);
    }

    /// Sets the amount of water so that `fraction` of the surface is sea,
    /// and makes that sea level the terrain's zero.
    pub fn fill_ocean(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &mut Terrain,
        fraction: f64,
    ) {
        if fraction <= 0.0 {
            self.water = 0.0;
        } else {
            let mut cells: Vec<CellId> = grid.cells().collect();
            cells.sort_by(|&a, &b| {
                self.dry[a as usize]
                    .total_cmp(&self.dry[b as usize])
                    .then(a.cmp(&b))
            });
            let mut sum = 0.0;
            let goal = fraction * 4.0 * std::f64::consts::PI;
            let mut level = self.dry[cells[0] as usize];
            for &c in &cells {
                if sum >= goal {
                    break;
                }
                sum += grid.area(c);
                level = self.dry[c as usize];
            }
            // Just above the last cell the sea should reach.
            self.water = self.water_for(grid, level + 0.5);
        }
        self.physics = crate::Physics::new(planet, self.water / planet.body.surface_area());
        self.level_sea(grid, 0.0);
        self.datum = if fraction > 0.0 {
            self.sea
        } else {
            mean(grid, &self.dry)
        };
        terrain.reshape(grid, &self.heights(), self.sea - self.datum);
        self.solve_motion(grid);
        self.publish(grid, planet, terrain);
    }

    /// The world before its plates begin to move.
    fn start(
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        seed: u64,
        options: &GenerateOptions,
    ) -> Geology {
        let ocean = planet.terrain.ocean_fraction;
        // Earth's seas are ~3.7 km deep; begin with that depth.
        let water = ocean * planet.body.surface_area() * 3_700.0;
        let mut g = Geology::empty(grid, planet, seed, water);
        let key = derive_key(seed, &[GEOLOGY_DOMAIN, 1]);
        let noise = Noise3::new(key);
        // Continental crust reaches beyond the shore: shelves and slopes are
        // about a quarter of its area.
        let share = (1.35 * (1.0 - ocean)).min(if ocean < 0.3 { 0.6 } else { 1.0 });
        let f = 1.4 * planet.terrain.continent_scale.max(0.1);
        let raw: Vec<f64> = grid
            .cells()
            .map(|c| {
                let p = grid.position(c) * f;
                noise.fbm(p.x, p.y, p.z, 5, 0.5)
            })
            .collect();
        let mut order: Vec<CellId> = grid.cells().collect();
        order.sort_by(|&a, &b| raw[b as usize].total_cmp(&raw[a as usize]).then(a.cmp(&b)));
        let mut continental = vec![false; grid.cell_count()];
        let mut sum = 0.0;
        for &c in &order {
            if sum >= share * 4.0 * std::f64::consts::PI {
                break;
            }
            sum += grid.area(c);
            continental[c as usize] = true;
        }
        let t = g.mantle.temperature;
        let settled = g.physics.settled_lid(t);
        let ridge = g.physics.ridge_crust(t);
        let mut rng = Rng::stream(key, 2, 0, 0);
        let columns: Vec<(Column, f64, f64)> = grid
            .cells()
            .map(|c| {
                let p = grid.position(c);
                let lump = noise.fbm(p.x * 6.0 + 50.0, p.y * 6.0, p.z * 6.0, 3, 0.5);
                if continental[c as usize] {
                    let old = 1_000.0 + 2_000.0 * rng.f64();
                    (
                        Column::from_thickness([24_500.0 + 7_000.0 * lump, 10_500.0, 600.0, 100.0]),
                        settled,
                        -old,
                    )
                } else {
                    // Floor of mixed age; it is all recycled within ~150 Myr.
                    let age = 60.0 + 100.0 * lump;
                    let lid = 11_000.0 * age.max(1.0).sqrt();
                    (
                        Column::from_thickness([0.0, ridge * (1.0 + 0.3 * lump), 100.0, 20.0]),
                        lid.min(settled),
                        -age.max(0.0),
                    )
                }
            })
            .collect();
        g.lay_out(grid, &columns, options.plates);
        g.hang_slabs(grid);
        g.mantle.deep.refresh_flow(grid, &g.physics, t);
        g.sea = 2_300.0;
        g.refresh_heights(grid);
        g.level_sea(grid, 0.0);
        g.datum = g.sea;
        g
    }

    /// Crust to match an existing landscape, cut into plates that have not
    /// moved yet.
    pub fn from_terrain(
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &Terrain,
        seed: u64,
    ) -> Geology {
        let r2 = planet.body.radius().powi(2);
        let water: f64 = grid
            .cells()
            .filter(|&c| terrain.is_ocean(c))
            .map(|c| -terrain.height_above_sea(c) * grid.area(c) * r2)
            .sum();
        let mut g = Geology::empty(grid, planet, seed, water.max(0.0));
        let t = g.mantle.temperature;
        let settled = g.physics.settled_lid(t);
        let ridge = Column::from_thickness([0.0, g.physics.ridge_crust(t), 0.0, 0.0]);
        // Put the sea where Earth's stands over a ridge crest 2.6 km deep.
        g.sea = g.physics.dry_height(&ridge, 5_000.0, t) + 1_800.0;
        g.datum = g.sea - terrain.sea_level();
        let contraction = g.physics.contraction(t);
        let columns: Vec<(Column, f64, f64)> = grid
            .cells()
            .map(|c| {
                let target = g
                    .physics
                    .unload(terrain.elevation[c as usize] + g.datum, g.sea);
                let deep = terrain.height_above_sea(c) < -2_000.0;
                // Depth of the sea floor tells its age.
                let lid = if deep {
                    ((g.physics.crust_buoyancy(&ridge) - target) / contraction)
                        .clamp(5_000.0, settled)
                } else {
                    settled
                };
                let mut column = if deep {
                    ridge
                } else {
                    Column::from_thickness([0.0, 10_000.0, 300.0, 50.0])
                };
                // Make up the rest of the height with rock.
                let missing = target - g.physics.dry_height(&column, lid, t);
                let rock = if deep { BASALT } else { crate::rock::GRANITE };
                let per_metre = 1.0 - DENSITY[rock] / crate::physics::MANTLE_DENSITY;
                column.0[rock] = (column.0[rock] + missing / per_metre * DENSITY[rock]).max(1e6);
                let age = if deep {
                    (lid / 11_000.0).powi(2)
                } else {
                    1_500.0
                };
                (column, lid, -age)
            })
            .collect();
        g.lay_out(grid, &columns, GenerateOptions::default().plates);
        g.hang_slabs(grid);
        g.mantle.deep.refresh_flow(grid, &g.physics, t);
        g.refresh_heights(grid);
        g.water = g.water_for(grid, g.sea);
        // The landscape's vents stay until the plates have moved.
        for (v, vent) in g.map.volcanism.iter_mut().zip(&terrain.vents) {
            *v = vent * crate::VENT_MAGMA;
        }
        g.solve_motion(grid);
        g
    }

    /// Hangs slabs from the denser side of most plate
    /// boundaries. The planet has a past: its oldest ocean floor was already
    /// sinking when the history begins. Whether that is enough to keep the
    /// plates moving is up to the balance of forces; on a small, dry or cold
    /// world the slabs tear off and the lid locks.
    fn hang_slabs(&mut self, grid: &GeodesicGrid) {
        let reach = self.physics.slab_reach();
        let spacing = crate::grid_spacing(grid) * self.physics.radius;
        let layers = (reach / spacing).ceil().max(1.0) as usize;
        let mut rng = Rng::stream(self.seed, 5, 0, 0);
        let count = self.plates.len();
        let sinks: Vec<bool> = (0..count * count).map(|_| rng.chance(0.7)).collect();
        for a in 0..self.parcels.len() {
            let parcel = self.parcels[a].clone();
            if parcel.column.is_continental() {
                continue;
            }
            let p = parcel.plate as usize;
            // The neighbour plate, if this parcel sits at a boundary.
            let mut out = Vec3::ZERO;
            let mut other = None;
            for &nb in grid.neighbours(parcel.cell) {
                let b = self.map.parcel[nb as usize] as usize;
                let q = self.parcels[b].plate as usize;
                if q != p {
                    out += grid.position(nb) - grid.position(parcel.cell);
                    other = other.or(Some((q, b)));
                }
            }
            let Some((q, b)) = other else {
                continue;
            };
            let t = self.mantle.temperature;
            let float = |x: &Parcel| self.physics.dry_height(&x.column, x.lid, t);
            // Which side is the denser is a property of the two plates, so
            // compare their boundary crust, and let chance pick the pair.
            if !sinks[p.min(q) * count + p.max(q)] || float(&parcel) > float(&self.parcels[b]) {
                continue;
            }
            let x = grid.position(parcel.cell);
            let out = out - x * out.dot(x);
            if out.length() < 1e-9 {
                continue;
            }
            // The trench has been here for a while: older slabs lie below.
            let rate = self.physics.slab_weight(parcel.lid, t) * spacing * PAST_SPEED;
            self.mantle.deep.add_past(x, rate, &self.physics, t);
            let under = self.plates[q].id;
            let area = spacing * reach / layers as f64;
            for k in 0..layers {
                self.plates[p].slabs.push(Slab {
                    position: x,
                    direction: out.normalized(),
                    weight: self.physics.slab_weight(parcel.lid, t) * area,
                    area,
                    depth: reach * (k as f64 + 0.5) / layers as f64,
                    under,
                });
            }
        }
    }

    /// Lays columns (rock, lid, time formed) on the grid and cuts the sphere
    /// into plates.
    fn lay_out(&mut self, grid: &GeodesicGrid, columns: &[(Column, f64, f64)], plates: u32) {
        let n = grid.cell_count();
        let mut rng = Rng::stream(self.seed, 3, 0, 0);
        let size = self.physics.radius / dirtbox_core::consts::EARTH_RADIUS;
        // Bigger worlds hold more plates of the same size; tiny grids fewer.
        let count = ((plates as f64 * size) as usize).clamp(2, (n / 20).max(2));
        let noise = Noise3::new(derive_key(self.seed, &[4]));
        let seeds: Vec<(Vec3, f64)> = (0..count)
            .map(|_| {
                let p = Vec3::new(rng.normal(), rng.normal(), rng.normal()).normalized();
                // Uneven weights: a few great plates and many small ones.
                (p, 0.35 * rng.normal())
            })
            .collect();
        self.plates = (0..count).map(|i| Plate::new(i as u32, n, 0.0)).collect();
        self.next_plate = count as u32;
        self.parcels = grid
            .cells()
            .map(|c| {
                let p = grid.position(c);
                let q = p * 2.5;
                let warp = Vec3::new(
                    noise.fbm(q.x + 7.0, q.y, q.z, 3, 0.5),
                    noise.fbm(q.x, q.y + 13.0, q.z, 3, 0.5),
                    noise.fbm(q.x, q.y, q.z + 19.0, 3, 0.5),
                ) * 0.5;
                let x = (p + warp).normalized();
                let plate = (0..count)
                    .max_by(|&a, &b| {
                        (x.dot(seeds[a].0) + seeds[a].1)
                            .total_cmp(&(x.dot(seeds[b].0) + seeds[b].1))
                            .then(b.cmp(&a))
                    })
                    .unwrap() as u32;
                let (column, lid, formed) = columns[c as usize];
                Parcel {
                    plate,
                    cell: c,
                    column,
                    lid,
                    formed,
                    magma: 0.0,
                    gas: 0.0,
                }
            })
            .collect();
        self.rebuild_rasters();
        self.settle_plates(grid);
        self.look(grid);
        debug_assert!(self.map.parcel.iter().all(|&a| a != NONE));
    }
}

fn mean(grid: &GeodesicGrid, values: &[f64]) -> f64 {
    grid.cells()
        .map(|c| values[c as usize] * grid.area(c))
        .sum::<f64>()
        / (4.0 * std::f64::consts::PI)
}
