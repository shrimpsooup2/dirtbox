//! Wear and tear: rivers, ice and waves strip rock from high ground and lay
//! it down in basins and on the sea floor; the sea finds its level.

use dirtbox_core::consts::SEA_WATER_DENSITY;
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{Drainage, Terrain};

use crate::physics::{MANTLE_DENSITY, Physics};
use crate::rock::{CARBONATE, CARBONATE_PER_MOL, Column, DENSITY, SEDIMENT};
use crate::{Geology, NONE};

/// Rate constant of river erosion, E = K √Q S²: E in m per year with Q in m³
/// per year and S the slope between cells. Only floods strong enough to move
/// the stones on its bed let a river cut, so erosion grows faster than the
/// slope (global surveys give S^1.7 to S^2.6). Calibrated on Earth: a few
/// tenths of a mm per year where rivers drop 1 km per 100 km, a few
/// thousandths on old, flat shields.
const RIVER_EROSION: f64 = 1.3e-5;
/// Ice at its melting point grinds this many times faster than the same
/// flow of water; ice frozen to its bed protects the ground.
const WARM_ICE: f64 = 4.0;
const COLD_ICE: f64 = 0.1;
/// Below this mean temperature glaciers are frozen to their beds, K.
const COLD_BASED: f64 = 253.0;
/// Snow and ice that count as a glacier, kg m⁻².
const GLACIER: f64 = 2_000.0;
/// How fast waves cut back a hard-rock coast, m per year.
const CLIFF_RETREAT: f64 = 1.0e-3;
/// Distance mud drifts before it settles on the sea floor, m.
const SEA_DRIFT: f64 = 350e3;
/// Depth to which waves keep the shelf swept, m.
const WAVE_BASE: f64 = 120.0;
/// Below this depth limestone dissolves again, m.
const CARBONATE_DEPTH: f64 = 4_500.0;
/// Share of the mud passing through a hollow that settles in it.
const BASIN_TRAP: f64 = 0.7;

/// What the weather does to the ground, per world cell.
#[derive(Clone, Debug)]
pub struct Weather {
    /// Water running off the land, m per year.
    pub runoff: Vec<f64>,
    /// Mean temperature at the ground, K.
    pub temperature: Vec<f64>,
    /// Snow and ice lying on land, kg m⁻².
    pub ice: Vec<f64>,
    /// Water locked up in ice on land, m³.
    pub ice_volume: f64,
    /// Mean surface temperature of the planet, K.
    pub mean_temperature: f64,
}

impl Weather {
    /// The same mild weather everywhere, for running geology without a
    /// climate. Rain needs seas to come from.
    pub fn uniform(cells: usize, ocean_fraction: f64) -> Self {
        Self {
            runoff: vec![0.3 * (ocean_fraction / 0.5).min(1.0); cells],
            temperature: vec![285.0; cells],
            ice: vec![0.0; cells],
            ice_volume: 0.0,
            mean_temperature: 288.0,
        }
    }
}

/// The sea level at which `volume` m³ of water fills the basins of a surface
/// with unloaded heights `dry`. The water's weight deepens the basins.
pub(crate) fn sea_level_for(
    grid: &GeodesicGrid,
    physics: &Physics,
    dry: &[f64],
    volume: f64,
    guess: f64,
) -> f64 {
    let r2 = physics.radius * physics.radius;
    let stretch = 1.0 / (1.0 - SEA_WATER_DENSITY / MANTLE_DENSITY);
    let holds = |sea: f64| -> f64 {
        grid.cells()
            .map(|c| (sea - dry[c as usize]).max(0.0) * grid.area(c))
            .sum::<f64>()
            * r2
            * stretch
    };
    let lowest = dry.iter().copied().fold(f64::MAX, f64::min);
    if volume <= 0.0 {
        return lowest - 1.0;
    }
    let (mut lo, mut hi) = (guess - 50.0, guess + 50.0);
    while holds(lo) > volume {
        lo -= 2.0 * (hi - lo);
    }
    while holds(hi) < volume {
        hi += 2.0 * (hi - lo);
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if holds(mid) < volume {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

impl Geology {
    /// Water that would fill the basins to a given sea level, m³.
    pub(crate) fn water_for(&self, grid: &GeodesicGrid, sea: f64) -> f64 {
        let r2 = self.physics.radius * self.physics.radius;
        let stretch = 1.0 / (1.0 - SEA_WATER_DENSITY / MANTLE_DENSITY);
        grid.cells()
            .map(|c| (sea - self.dry[c as usize]).max(0.0) * grid.area(c))
            .sum::<f64>()
            * r2
            * stretch
    }

    /// Erodes, carries and lays down rock for `dt` Myr. `terrain` holds the
    /// current shape of the ground.
    pub(crate) fn wear(
        &mut self,
        grid: &GeodesicGrid,
        terrain: &Terrain,
        weather: &Weather,
        dt: f64,
    ) {
        let n = grid.cell_count();
        let radius = self.physics.radius;
        let r2 = radius * radius;
        let years = dt * 1e6;
        let area: Vec<f64> = grid.cells().map(|c| grid.area(c) * r2).collect();
        let drainage = Drainage::build(grid, terrain);
        let sea = terrain.sea_level();
        let land = |i: usize| !terrain.ocean_mask()[i];
        let runoff: Vec<f64> = (0..n)
            .map(|i| if land(i) { weather.runoff[i] } else { 0.0 })
            .collect();
        let flow = drainage.accumulate(&runoff, &area); // m³ per year

        // --- Strip rock, from the river mouths up -------------------------
        // Rivers cut down toward the cell below. Solved implicitly along
        // each river (Braun & Willett 2013), so any step length is stable.
        // Losing a metre of rock lowers the ground only ~0.2 m, because the
        // lightened crust floats up; erosion then goes on for much longer.
        let mut height = terrain.elevation.clone();
        let mut lost = vec![0.0; n]; // kg m⁻²
        for &c in drainage.order.iter().rev() {
            let i = c as usize;
            let Some(r) = drainage.receiver[i] else {
                continue;
            };
            let base = if terrain.is_ocean(r) {
                sea
            } else {
                height[r as usize]
            };
            let a = self.map.parcel[i];
            if a == NONE {
                continue;
            }
            let column = &self.parcels[a as usize].column;
            let sinks_back = 1.0 - surface_density(column) / MANTLE_DENSITY;
            let distance = {
                let range = grid.neighbour_range(c);
                let k = range
                    .clone()
                    .find(|&k| grid.neighbour_ids()[k] == r)
                    .unwrap_or(range.start);
                grid.centre_distances()[k] * radius
            };
            let agent = if weather.ice[i] > GLACIER {
                if weather.temperature[i] > COLD_BASED {
                    WARM_ICE
                } else {
                    COLD_ICE
                }
            } else {
                1.0
            };
            let mut lowering = 0.0;
            if height[i] > base {
                let k = RIVER_EROSION * column.erodibility() * agent * flow[i].sqrt();
                let f = k * years * sinks_back / (distance * distance);
                // f u² + u = u₀, for the drop u to the cell below.
                let drop = height[i] - base;
                let left = 2.0 * drop / (1.0 + (1.0 + 4.0 * f * drop).sqrt());
                lowering += drop - left;
            }
            // Waves eat the coast.
            let coast: f64 = grid
                .neighbour_range(c)
                .filter(|&k| terrain.is_ocean(grid.neighbour_ids()[k]))
                .map(|k| grid.edge_lengths()[k] * radius)
                .sum();
            if coast > 0.0 {
                let above = (height[i] - sea).max(0.0);
                let share = 1.0 - (-CLIFF_RETREAT * years * coast / area[i]).exp();
                lowering = lowering.max(above * share * sinks_back);
            }
            height[i] -= lowering;
            lost[i] = lowering / sinks_back * surface_density(column);
        }

        // --- Take it from the crust and carry it down ---------------------
        let mut load = vec![0.0; n]; // kg of mud arriving at each cell
        let mut settled = vec![0.0; n]; // kg laid down
        self.erosion.iter_mut().for_each(|e| *e = 0.0);
        for &c in &drainage.order {
            let i = c as usize;
            let taken = self.strip(grid, c, lost[i] * area[i]);
            self.tally.eroded += taken;
            self.erosion[i] = taken / (DENSITY[SEDIMENT] * area[i] * years);
            // Hollows trap mud until they fill.
            let depth = drainage.basin_depth[i];
            if depth > 1.0 {
                let room = depth / buoyant_rise(false) * DENSITY[SEDIMENT] * area[i];
                let stays = (load[i] * BASIN_TRAP).min(room);
                settled[i] += stays;
                load[i] -= stays;
            }
            let down = load[i] + taken;
            load[i] = 0.0;
            match drainage.receiver[i] {
                Some(r) => load[r as usize] += down,
                None => settled[i] += down,
            }
        }
        self.settle_at_sea(grid, terrain, &height, &mut load, &mut settled, &area);
        for c in grid.cells() {
            if settled[c as usize] > 0.0 {
                let mut rock = Column::default();
                rock.0[SEDIMENT] = settled[c as usize];
                self.lay_down(grid, c, &rock);
            }
        }
        self.lay_limestone(grid, terrain, &area);
    }

    /// Mud from the rivers drifts out over the shelf, fills it to the depth
    /// waves reach, and slides on into deeper water.
    fn settle_at_sea(
        &self,
        grid: &GeodesicGrid,
        terrain: &Terrain,
        height: &[f64],
        load: &mut [f64],
        settled: &mut [f64],
        area: &[f64],
    ) {
        let sea = terrain.sea_level();
        let mut cells: Vec<CellId> = grid.cells().filter(|&c| terrain.is_ocean(c)).collect();
        // Shallow to deep; ties by id.
        cells.sort_by(|&a, &b| {
            height[b as usize]
                .total_cmp(&height[a as usize])
                .then(a.cmp(&b))
        });
        for c in cells {
            let i = c as usize;
            if load[i] <= 0.0 {
                continue;
            }
            let size = area[i].sqrt();
            let room = (sea - WAVE_BASE - height[i]).max(0.0) / buoyant_rise(true)
                * DENSITY[SEDIMENT]
                * area[i];
            let below: Vec<(usize, f64)> = grid
                .neighbours(c)
                .iter()
                .filter(|&&nb| terrain.is_ocean(nb))
                .map(|&nb| (nb as usize, height[i] - height[nb as usize]))
                .filter(|&(j, drop)| drop > 0.0 || (drop == 0.0 && j as CellId > c))
                .collect();
            if below.is_empty() {
                settled[i] += load[i];
                load[i] = 0.0;
                continue;
            }
            let stays = (load[i] * (1.0 - (-size / SEA_DRIFT).exp())).min(room);
            settled[i] += stays;
            let on = load[i] - stays;
            load[i] = 0.0;
            let total: f64 = below.iter().map(|b| b.1.max(1e-6)).sum();
            for (j, drop) in below {
                load[j] += on * drop.max(1e-6) / total;
            }
        }
    }

    /// Carbon that weathering took from the air settles as limestone: mostly
    /// on sunlit shelves, some as ooze on the deep sea floor above the depth
    /// where it dissolves.
    fn lay_limestone(&mut self, grid: &GeodesicGrid, terrain: &Terrain, area: &[f64]) {
        if self.carbonate_due <= 0.0 {
            return;
        }
        let weight = |c: CellId| {
            let depth = -terrain.height_above_sea(c);
            if !terrain.is_ocean(c) || depth > CARBONATE_DEPTH {
                0.0
            } else if depth < 200.0 {
                5.0
            } else {
                1.0
            }
        };
        let mut total: f64 = grid.cells().map(|c| weight(c) * area[c as usize]).sum();
        // A sea with no shallow floor, or no sea: it settles everywhere.
        let everywhere = total <= 0.0;
        if everywhere {
            total = area.iter().sum();
        }
        let mass = self.carbonate_due * CARBONATE_PER_MOL;
        self.carbonate_due = 0.0;
        for c in grid.cells() {
            let w = if everywhere { 1.0 } else { weight(c) };
            if w > 0.0 {
                let mut rock = Column::default();
                rock.0[CARBONATE] = mass * w * area[c as usize] / total;
                self.lay_down(grid, c, &rock);
            }
        }
    }

    /// Takes up to `mass` kg off the top of the crust at a world cell and
    /// returns what came off as mud, kg. Limestone dissolves on the way to
    /// the sea and settles out there again.
    fn strip(&mut self, grid: &GeodesicGrid, c: crate::CellId, mass: f64) -> f64 {
        if mass <= 0.0 {
            return 0.0;
        }
        let r2 = self.physics.radius * self.physics.radius;
        let mut residents = self.residents(c);
        let mut area = self.view.home_area[c as usize];
        if residents.is_empty() {
            let a = self.map.parcel[c as usize];
            if a == NONE {
                return 0.0;
            }
            residents.push(a as usize);
            area = grid.area(self.parcels[a as usize].cell) * r2;
        }
        let mut mud = 0.0;
        for a in residents {
            let own = grid.area(self.parcels[a].cell) * r2;
            let out = self.parcels[a].column.strip(mass / area);
            let lime = out.0[CARBONATE] * own;
            self.carbonate_due += lime / CARBONATE_PER_MOL;
            mud += out.mass() * own - lime;
        }
        mud
    }
}

/// Density of the rock being worn away, kg m⁻³.
fn surface_density(column: &Column) -> f64 {
    let e = column.exposure();
    (0..crate::ROCKS).map(|i| e[i] * DENSITY[i]).sum()
}

/// Height gained per metre of mud laid down, after the crust has sunk under
/// it. Under the sea the mud also displaces water.
fn buoyant_rise(under_water: bool) -> f64 {
    let above = if under_water { SEA_WATER_DENSITY } else { 0.0 };
    (MANTLE_DENSITY - DENSITY[SEDIMENT]) / (MANTLE_DENSITY - above)
}
