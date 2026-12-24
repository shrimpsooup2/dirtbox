//! Water on and under the land (design §4.10): soils, groundwater, wetlands,
//! rivers and lakes.
//!
//! Cells are ~200 km across, far larger than most of these, so each cell
//! describes its water as shares of its area. Its own hills decide them
//! (TOPMODEL, Beven & Kirkby 1979):
//!
//! - **Soil** is as deep as rock turns to soil faster than rivers strip it. It
//!   has a topsoil, which feeds evaporation, and a subsoil only roots reach.
//!   Water that both let through recharges the groundwater.
//! - **Groundwater** drains to the rivers faster the nearer the water table is
//!   to the surface and the steeper the land. That is what keeps rivers
//!   running between rains. Where the table meets the surface, the ground is a
//!   **wetland**.
//! - **Frost** creeps down from the surface in cold seasons and thaws from the
//!   top in warm ones (Stefan's law). Where it outlasts the summers it is
//!   permafrost: water can't drain through it, so the thawed layer above turns
//!   to bog.
//! - **Rivers** hold water on its way: Manning's law sets how fast it flows.
//! - **Lakes** lie in the landscape's closed hollows. A lake's volume sets its
//!   level, and its level its area; one that rises to the rim spills over.
//!
//! Every kilogram is accounted for: [`LandWater::total`] sums all stores.

use dirtbox_core::consts::{FRESH_WATER_DENSITY as WATER, LATENT_FUSION};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{Drainage, Terrain};

use crate::transport::Geometry;

// --- Soil -------------------------------------------------------------------
/// Rock turns to soil at this rate under bare ground, m per year, and ever more
/// slowly under a thicker blanket, whose e-folding depth is `SOIL_BLANKET`, m
/// (Heimsath et al. 1997).
const SOIL_MAKING: f64 = 3.0e-4;
const SOIL_BLANKET: f64 = 0.5;
/// Deepest soil that matters to roots, and the thin patches left on bare rock, m.
const DEEPEST_SOIL: f64 = 2.0;
const THINNEST_SOIL: f64 = 0.1;
/// Depth of the topsoil, m.
pub const TOPSOIL: f64 = 0.3;
/// Water that soil holds against gravity but gives up to roots, kg m⁻³.
const SOIL_HOLDS: f64 = 150.0;
/// How unevenly soils wet up: the share of new water that passes through a
/// layer is (wetness)^this, because parts of a cell fill before others
/// (Bergström 1995).
const UNEVENNESS: i32 = 2;
/// Rain that ground can take in, kg m⁻² s⁻¹, bare and crusted or under plants.
const BARE_INTAKE: f64 = 1.5e-3;
const PLANTED_INTAKE: f64 = 1.0e-2;
/// Share of the area and time of a rainy day in which its rain falls.
const STORM_SHARE: f64 = 0.1;

// --- Evaporation --------------------------------------------------------------
/// Transpiration of a closed canopy with all the water it wants, relative to
/// open water: leaves breathe through pores.
pub const CANOPY_BREATHES: f64 = 0.85;
/// Roots keep up until the soil has given up this share of its water.
const EASY_WATER: f64 = 0.5;
/// Share of its roots that must stand in moist soil for a plant to get all the
/// water it wants: those roots then draw harder (Jarvis 1989).
pub const ROOTS_COPE: f64 = 0.5;

// --- Groundwater --------------------------------------------------------------
/// Water released per metre the table falls, as a share of the rock's volume.
const YIELD: f64 = 0.15;
/// How fast the ground tightens with depth, m⁻¹ (Niu et al. 2005).
const TIGHTENING: f64 = 2.5;
/// Drainage of ground that is full to the surface, per unit of slope,
/// kg m⁻² s⁻¹. Average hills (slope 0.08) then drain at 5.5e-3.
const FULL_DRAINAGE: f64 = 0.07;
/// Share of a cell lying low enough to be wet when the table is at the surface.
const LOW_GROUND: f64 = 0.4;
/// Depth to which rock holds water in its pores, m. A full aquifer then holds
/// 150 m of water, as Earth's upper crust does (Gleeson et al. 2016).
pub const DEEPEST_TABLE: f64 = 1000.0;
/// How well water seeps through regional aquifers, m² s⁻¹, and the depth over
/// which that ability fades, m.
const TRANSMISSIVITY: f64 = 2.0e-3;
const SEEP_FADE: f64 = 100.0;

// --- Frost --------------------------------------------------------------------
/// Heat conducted by soil and by snow, W m⁻¹ K⁻¹, and the density of snow on
/// the ground, kg m⁻³.
const SOIL_CONDUCTS: f64 = 1.2;
const SNOW_CONDUCTS: f64 = 0.2;
const SNOW_DENSITY: f64 = 300.0;
/// Water that freezes in a cubic metre of wet ground, kg.
const GROUND_WATER: f64 = 300.0;
/// Frost this deep shuts off the groundwater below it, m.
const SEALING_FROST: f64 = 0.5;
/// Deepest that one winter freezes the ground, m.
const SEASONAL_FROST: f64 = 3.0;
/// Rain and meltwater that frozen ground still takes in.
const FROZEN_INTAKE: f64 = 0.15;

// --- Rivers -------------------------------------------------------------------
/// River width, m, is this times √(discharge in m³/s), fitted to rivers of all
/// sizes (Moody & Troutman 2002).
const RIVER_WIDTH: f64 = 7.2;
/// Roughness of river beds (Manning's n), s m^(-1/3).
const RIVER_ROUGHNESS: f64 = 0.035;
/// Length of a river over the straight line between its ends.
const SINUOSITY: f64 = 1.3;
/// Gentlest slope of a river (guard for flat maps; the lower Amazon's is 2e-5).
const LEAST_SLOPE: f64 = 1.0e-5;

/// Share of land that brooks too small for the map cover where they run all
/// year, and the runoff that this takes, kg m⁻² s⁻¹ (300 mm a year). With the
/// rivers they make up Earth's 0.6% (Allen & Pavelsky 2018).
const BROOKS: f64 = 0.005;
const BROOKS_RUN: f64 = 300.0 / 3.156e7;

/// A river as someone on its bank sees it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct River {
    /// Width and mean depth, m.
    pub width: f64,
    pub depth: f64,
    /// Speed of its current, m s⁻¹.
    pub speed: f64,
}

/// Marks a cell outside every hollow.
const NONE: u32 = u32::MAX;

/// The shape of the ground, as water sees it. Fixed until the terrain changes.
struct Landform {
    land: Vec<bool>,
    /// Water the topsoil and the subsoil can hold for plants, kg m⁻².
    top_capacity: Vec<f64>,
    sub_capacity: Vec<f64>,
    /// Drainage of full ground to the rivers, kg m⁻² s⁻¹.
    drainage: Vec<f64>,
    /// Height between the lowest and highest ground of the cell, m.
    spread: Vec<f64>,
    /// Channel length through each cell, m, and its shape factor κ: a flow of
    /// Q m³/s has a cross-section of κ·Q^0.8 m².
    river_length: Vec<f64>,
    river_shape: Vec<f64>,
    /// Hollow each cell lies in, or `NONE`.
    hollow: Vec<u32>,
    hollows: Vec<Hollow>,
}

/// A closed hollow of the landscape, which may hold a lake.
struct Hollow {
    /// Its cells; the first is the one beside the outlet.
    cells: Vec<CellId>,
    /// Height of the rim where a full lake spills over, m.
    rim: f64,
}

/// All liquid water on and under the land.
pub struct LandWater {
    form: Landform,
    /// Water in the topsoil and subsoil that plants can use, kg m⁻².
    pub topsoil: Vec<f64>,
    pub subsoil: Vec<f64>,
    /// Depth of the water table below the surface, m (0 in the ocean).
    pub water_table: Vec<f64>,
    /// Depth of the bottom of the frost, and of the layer thawed above it, m.
    pub frost: Vec<f64>,
    pub thaw: Vec<f64>,
    /// Whether the surface froze in the last step.
    freezing: Vec<bool>,
    /// Water in river channels, kg per cell.
    pub channel: Vec<f64>,
    /// Lake water in each cell, kg per cell.
    pub lake: Vec<f64>,
    /// Shares of each cell under lakes and saturated to the surface.
    pub lake_share: Vec<f64>,
    pub wetland: Vec<f64>,
    /// River discharge leaving each cell, m³ s⁻¹.
    pub discharge: Vec<f64>,
    /// Water on its way to the channels since they were last routed, kg m⁻².
    to_rivers: Vec<f64>,
    /// Running yearly means, kg m⁻² s⁻¹: water leaving the ground for the
    /// rivers, the part of it that groundwater supplies, what an open lake
    /// would lose (evaporation less rain), and what did evaporate.
    runoff: Vec<f64>,
    baseflow: Vec<f64>,
    lake_loss: Vec<f64>,
    evaporated: Vec<f64>,
    /// Running yearly mean of `discharge`, m³ s⁻¹.
    mean_discharge: Vec<f64>,
    /// Water that entered the topsoil, the subsoil and the groundwater in the
    /// last step, kg m⁻² s⁻¹.
    entered: Vec<[f64; 3]>,
    /// Water that roots drew from the topsoil, the subsoil and the water table
    /// in the last step, and what dried off bare ground, kg m⁻² s⁻¹.
    drawn: Vec<[f64; 3]>,
    dried: Vec<f64>,
    /// Planet time those means cover so far, s.
    covered: f64,
}

/// Share of a cell's dry ground where the water table lies less than `depth` m
/// down, 0–1, when it lies `table` m down on average. Hollows are nearer to it
/// than ridges are.
pub fn table_within(table: f64, depth: f64) -> f64 {
    let steep = 0.5 * TIGHTENING;
    let above = depth - table;
    if above <= 0.0 {
        LOW_GROUND * (steep * above).exp()
    } else {
        let high = 1.0 - LOW_GROUND;
        1.0 - high * (-steep * LOW_GROUND / high * above).exp()
    }
}

/// How a cell's plants draw water out of the ground.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Roots {
    /// Shares of their fine roots in the topsoil and in the subsoil, 0–1.
    pub top: f64,
    pub sub: f64,
    /// Share of the ground where roots reach the water table, 0–1.
    pub tap: f64,
    /// How far the leaves open their pores, 0–1: only as far as their
    /// photosynthesis has use for CO₂.
    pub open: f64,
}

impl Default for Roots {
    /// Roots about 1 m deep, under leaves with all pores open.
    fn default() -> Self {
        Self {
            top: 0.6,
            sub: 0.4,
            tap: 0.0,
            open: 1.0,
        }
    }
}

/// What each store would give up to the air in a cell, kg m⁻² s⁻¹.
#[derive(Clone, Copy, Debug, Default)]
pub struct Drying {
    pub lake: f64,
    pub marsh: f64,
    /// From the topsoil, through bare ground.
    pub bare: f64,
    /// Through roots: from the topsoil, the subsoil and the water table.
    pub top: f64,
    pub sub: f64,
    pub tapped: f64,
    /// From snow, which takes its heat of melting too.
    pub snow: f64,
}

impl Drying {
    /// Keeps only `share` of what the ground gives up.
    pub fn shrink(&mut self, share: f64) {
        for rate in [
            &mut self.lake,
            &mut self.marsh,
            &mut self.bare,
            &mut self.top,
            &mut self.sub,
            &mut self.tapped,
        ] {
            *rate *= share;
        }
    }

    pub fn total(&self) -> f64 {
        self.lake + self.marsh + self.bare + self.top + self.sub + self.tapped + self.snow
    }
}

impl Landform {
    fn build(grid: &GeodesicGrid, geo: &Geometry, terrain: &Terrain, drainage: &Drainage) -> Self {
        let n = grid.cell_count();
        let elev = &terrain.elevation;
        let depth: Vec<f64> = (0..n)
            .map(|i| {
                (SOIL_BLANKET * (SOIL_MAKING / terrain.erosion[i].max(1e-9)).ln())
                    .clamp(THINNEST_SOIL, DEEPEST_SOIL)
            })
            .collect();
        let relief: Vec<f64> = (0..n).map(|i| terrain.local_relief(i)).collect();
        // Relief grows with the square root of the window's width.
        let spread: Vec<f64> = (0..n)
            .map(|i| (relief[i] * (geo.area[i].sqrt() / 10e3).sqrt()).max(1.0))
            .collect();
        // Rivers run along the lowest ground of each cell, and always down.
        let mut bed = vec![terrain.sea_level(); n];
        for &c in drainage.order.iter().rev() {
            let i = c as usize;
            let below = drainage.receiver[i].map_or(f64::MIN, |r| bed[r as usize]);
            bed[i] = (elev[i] - 0.5 * spread[i]).max(below);
        }
        let mut river_length = vec![0.0; n];
        let mut river_shape = vec![0.0; n];
        for &c in &drainage.order {
            let i = c as usize;
            // Straight distance to the next cell down.
            let distance = drainage.receiver[i]
                .and_then(|r| {
                    let k = geo.edges(i).find(|&k| geo.neighbour[k] == r as usize)?;
                    Some((geo.edge_length[k] / geo.conductance[k], bed[r as usize]))
                })
                .map(|(d, below)| (d, (bed[i] - below) / d));
            let (straight, slope) = distance.unwrap_or((geo.area[i].sqrt(), 0.0));
            river_length[i] = straight * SINUOSITY;
            let slope = (slope / SINUOSITY).max(LEAST_SLOPE);
            river_shape[i] =
                RIVER_WIDTH * (RIVER_ROUGHNESS / (RIVER_WIDTH * slope.sqrt())).powf(0.6);
        }
        // Closed hollows, found downstream first: a cell below the water level
        // of a full hollow joins the hollow it drains into.
        let mut hollow = vec![NONE; n];
        let mut hollows: Vec<Hollow> = Vec::new();
        for &c in drainage.order.iter().rev() {
            let i = c as usize;
            let bottom = drainage.receiver[i].is_none();
            if drainage.basin_depth[i] <= 1.0 && !bottom {
                continue;
            }
            let below = drainage.receiver[i].map_or(NONE, |r| hollow[r as usize]);
            if below != NONE {
                hollow[i] = below;
                hollows[below as usize].cells.push(c);
            } else {
                hollow[i] = hollows.len() as u32;
                hollows.push(Hollow {
                    cells: vec![c],
                    // The lowest point of a world without a sea has no way out.
                    rim: if bottom {
                        f64::INFINITY
                    } else {
                        elev[i] + drainage.basin_depth[i]
                    },
                });
            }
        }
        Self {
            land: terrain.ocean_mask().iter().map(|&o| !o).collect(),
            top_capacity: depth.iter().map(|d| d.min(TOPSOIL) * SOIL_HOLDS).collect(),
            sub_capacity: depth
                .iter()
                .map(|d| (d - TOPSOIL).max(0.0) * SOIL_HOLDS)
                .collect(),
            // Hillsides rise over about 2.5 km for the relief of a 10 km window.
            drainage: relief.iter().map(|r| FULL_DRAINAGE * r / 2_500.0).collect(),
            spread,
            river_length,
            river_shape,
            hollow,
            hollows,
        }
    }

    /// Share of a cell below `level`, and the mean depth of water over the
    /// whole cell, m. Its ground is spread evenly between lowest and highest.
    fn flooded(&self, terrain: &Terrain, cell: CellId, level: f64) -> (f64, f64) {
        let i = cell as usize;
        let spread = self.spread[i];
        let above = level - (terrain.elevation[i] - 0.5 * spread);
        if above <= 0.0 {
            (0.0, 0.0)
        } else if above < spread {
            (above / spread, above * above / (2.0 * spread))
        } else {
            (1.0, above - 0.5 * spread)
        }
    }

    /// Water a hollow holds when it is filled to `level`, kg.
    fn volume(&self, terrain: &Terrain, geo: &Geometry, hollow: &Hollow, level: f64) -> f64 {
        hollow
            .cells
            .iter()
            .map(|&c| self.flooded(terrain, c, level).1 * geo.area[c as usize] * WATER)
            .sum()
    }

    /// The level at which `amount`, a rising function of level, reaches
    /// `target`, m; at most the hollow's rim.
    fn level(
        &self,
        terrain: &Terrain,
        hollow: &Hollow,
        target: f64,
        amount: impl Fn(f64) -> f64,
    ) -> f64 {
        let bottom = hollow
            .cells
            .iter()
            .map(|&c| terrain.elevation[c as usize] - 0.5 * self.spread[c as usize])
            .fold(f64::MAX, f64::min);
        let mut low = bottom;
        let mut high = if hollow.rim.is_finite() {
            hollow.rim
        } else {
            let mut reach = 1.0;
            while amount(bottom + reach) < target && reach < 1e6 {
                reach *= 2.0;
            }
            bottom + reach
        };
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if amount(mid) < target {
                low = mid;
            } else {
                high = mid;
            }
        }
        0.5 * (low + high)
    }
}

impl LandWater {
    pub fn new(
        grid: &GeodesicGrid,
        geo: &Geometry,
        terrain: &Terrain,
        drainage: &Drainage,
    ) -> Self {
        let n = grid.cell_count();
        let form = Landform::build(grid, geo, terrain, drainage);
        // Half-full soils, and a table a few metres down: rain and rivers find
        // their own balance within a year or two.
        let land = |i: usize, x: f64| if terrain.ocean_mask()[i] { 0.0 } else { x };
        let mut water = Self {
            topsoil: (0..n)
                .map(|i| land(i, 0.5 * form.top_capacity[i]))
                .collect(),
            subsoil: (0..n)
                .map(|i| land(i, 0.5 * form.sub_capacity[i]))
                .collect(),
            water_table: (0..n).map(|i| land(i, 3.0)).collect(),
            frost: vec![0.0; n],
            thaw: vec![0.0; n],
            freezing: vec![false; n],
            form,
            channel: vec![0.0; n],
            lake: vec![0.0; n],
            lake_share: vec![0.0; n],
            wetland: vec![0.0; n],
            discharge: vec![0.0; n],
            to_rivers: vec![0.0; n],
            runoff: vec![0.0; n],
            baseflow: vec![0.0; n],
            lake_loss: vec![0.0; n],
            evaporated: vec![0.0; n],
            mean_discharge: vec![0.0; n],
            entered: vec![[0.0; 3]; n],
            drawn: vec![[0.0; 3]; n],
            dried: vec![0.0; n],
            covered: 0.0,
        };
        water.map_wetlands(terrain);
        water
    }

    /// All water in one land cell's soil, ground, channels and lakes, kg.
    pub fn in_cell(&self, geo: &Geometry, i: usize) -> f64 {
        (self.topsoil[i] + self.subsoil[i] + self.groundwater(i) + self.to_rivers[i]) * geo.area[i]
            + self.channel[i]
            + self.lake[i]
    }

    /// Groundwater above the deepest table, kg m⁻².
    pub fn groundwater(&self, i: usize) -> f64 {
        (DEEPEST_TABLE - self.water_table[i]) * YIELD * WATER
    }

    /// All water in the ground, the rivers and the lakes of the land, kg.
    pub fn total(&self, geo: &Geometry) -> f64 {
        (0..self.lake.len())
            .filter(|&i| self.form.land[i])
            .map(|i| self.in_cell(geo, i))
            .sum()
    }

    /// Water a cell's soil can hold for plants, kg m⁻².
    pub fn soil_capacity(&self, i: usize) -> f64 {
        self.form.top_capacity[i] + self.form.sub_capacity[i]
    }

    /// How full of usable water the soil is, 0–1.
    pub fn soil_wetness(&self, i: usize) -> f64 {
        ((self.topsoil[i] + self.subsoil[i]) / self.soil_capacity(i)).clamp(0.0, 1.0)
    }

    /// How wet the topsoil is, 0–1.
    pub fn surface_wetness(&self, i: usize) -> f64 {
        (self.topsoil[i] / self.form.top_capacity[i]).clamp(0.0, 1.0)
    }

    /// How wet the ground of a cell is on average, 0–1, wetlands included and
    /// lakes left out.
    pub fn ground_wetness(&self, i: usize) -> f64 {
        let dry = (1.0 - self.lake_share[i] - self.wetland[i]).max(0.0);
        let land = dry + self.wetland[i];
        if land <= 0.0 {
            1.0
        } else {
            (dry * self.soil_wetness(i) + self.wetland[i]) / land
        }
    }

    /// How wet the subsoil is, 0–1 (0 where the soil has none).
    pub fn subsoil_wetness(&self, i: usize) -> f64 {
        let capacity = self.form.sub_capacity[i];
        if capacity > 0.0 {
            (self.subsoil[i] / capacity).clamp(0.0, 1.0)
        } else {
            0.0
        }
    }

    /// Depth of a cell's soil, m.
    pub fn soil_depth(&self, i: usize) -> f64 {
        self.soil_capacity(i) / SOIL_HOLDS
    }

    /// Water that entered the topsoil, the subsoil and the groundwater in the
    /// last step, kg m⁻² s⁻¹.
    pub fn entered(&self, i: usize) -> [f64; 3] {
        self.entered[i]
    }

    /// Water that roots drew from the topsoil, the subsoil and the water table
    /// in the last step, kg m⁻² s⁻¹.
    pub fn drawn(&self, i: usize) -> [f64; 3] {
        self.drawn[i]
    }

    /// Water that dried off bare ground in the last step, kg m⁻² s⁻¹.
    pub fn dried(&self, i: usize) -> f64 {
        self.dried[i]
    }

    /// Shares of the topsoil and the subsoil that aren't frozen, 0–1.
    pub fn thawed_layers(&self, i: usize) -> [f64; 2] {
        let (thaw, frost) = (self.thaw[i], self.frost[i]);
        if frost <= thaw {
            return [1.0; 2];
        }
        let depth = self.soil_depth(i);
        let free = |from: f64, to: f64| {
            if to <= from {
                return 0.0;
            }
            let frozen = (frost.min(to) - thaw.max(from)).max(0.0);
            (1.0 - frozen / (to - from)).clamp(0.0, 1.0)
        };
        [free(0.0, TOPSOIL.min(depth)), free(TOPSOIL, depth)]
    }

    /// How easily roots find water in the topsoil and the subsoil, 0–1.
    pub fn ease(&self, i: usize) -> [f64; 2] {
        let ease = |wet: f64| (wet / (1.0 - EASY_WATER)).min(1.0);
        let thawed = self.thawed_layers(i);
        [
            ease(self.surface_wetness(i)) * thawed[0],
            ease(self.subsoil_wetness(i)) * thawed[1],
        ]
    }

    /// Height between a cell's lowest and highest ground, m.
    pub fn spread(&self, i: usize) -> f64 {
        self.form.spread[i]
    }

    /// How firmly frost seals off the ground below, 0–1.
    fn sealed(&self, i: usize) -> f64 {
        ((self.frost[i] - self.thaw[i]) / SEALING_FROST).clamp(0.0, 1.0)
    }

    /// Freezes or thaws the ground for `dt` seconds under a surface at
    /// `celsius` °C and `snow` kg/m² of insulating snow. Heat crosses the snow
    /// and the ground that has already changed, and is used up freezing or
    /// thawing the water beyond (Stefan 1891).
    pub fn freeze(&mut self, i: usize, celsius: f64, snow: f64, dt: f64) {
        let blanket = snow / SNOW_DENSITY / SNOW_CONDUCTS;
        let moved = |depth: f64| {
            let resistance = depth.max(0.05) / SOIL_CONDUCTS + blanket;
            celsius.abs() * dt / (resistance * LATENT_FUSION * GROUND_WATER)
        };
        self.freezing[i] = celsius < 0.0;
        if celsius < 0.0 {
            if self.thaw[i] > 0.0 {
                // The thawed layer freezes from the top.
                self.thaw[i] = (self.thaw[i] - moved(0.3)).max(0.0);
            } else {
                self.frost[i] += moved(self.frost[i]);
            }
        } else if self.frost[i] > 0.0 {
            self.thaw[i] += moved(self.thaw[i]);
            if self.thaw[i] >= self.frost[i] {
                self.thaw[i] = 0.0;
                self.frost[i] = 0.0;
            }
        }
    }

    /// Mean depth of a cell's lakes, m (0 without any).
    pub fn lake_depth(&self, geo: &Geometry, i: usize) -> f64 {
        if self.lake_share[i] > 0.0 {
            self.lake[i] / (WATER * geo.area[i] * self.lake_share[i])
        } else {
            0.0
        }
    }

    /// Mean runoff of about the last year, kg m⁻² s⁻¹.
    pub fn annual_runoff(&self, i: usize) -> f64 {
        self.runoff[i]
    }

    /// Mean discharge of a cell's river over about the last year, m³ s⁻¹.
    pub fn annual_discharge(&self, i: usize) -> f64 {
        self.mean_discharge[i]
    }

    /// The river that leaves a cell, as it flows now.
    pub fn river(&self, i: usize) -> River {
        let flow = self.discharge[i].max(0.0);
        if flow <= 0.0 {
            return River::default();
        }
        let width = RIVER_WIDTH * flow.sqrt();
        let section = self.form.river_shape[i] * flow.powf(0.8);
        River {
            width,
            depth: section / width,
            speed: flow / section,
        }
    }

    /// Share of a cell that brooks too small for the map cover now. They run
    /// low when the river does.
    pub fn brooks(&self, i: usize) -> f64 {
        let usual = self.mean_discharge[i];
        let runs = if usual > 0.0 {
            (self.discharge[i] / usual).clamp(0.0, 1.0)
        } else {
            0.0
        };
        runs * BROOKS * (self.annual_runoff(i) / BROOKS_RUN).clamp(0.0, 1.0)
    }

    /// Share of a cell that rivers and brooks cover.
    pub fn streams(&self, geo: &Geometry, i: usize) -> f64 {
        let width = RIVER_WIDTH * self.discharge[i].max(0.0).sqrt();
        let river = (width * self.form.river_length[i] / geo.area[i]).min(1.0);
        river + BROOKS * (self.annual_runoff(i) / BROOKS_RUN).clamp(0.0, 1.0)
    }

    /// The cells of the hollow that a cell lies in, if any; the first is the
    /// one beside the outlet.
    pub fn lake_cells(&self, i: usize) -> Option<&[CellId]> {
        let hollow = self.form.hollows.get(self.form.hollow[i] as usize)?;
        Some(&hollow.cells)
    }

    /// The part of [`annual_runoff`](Self::annual_runoff) that groundwater supplied.
    pub fn annual_baseflow(&self, i: usize) -> f64 {
        self.baseflow[i]
    }

    /// What each store of a cell gives up to air that would take `potential`
    /// (kg m⁻² s⁻¹) from open water, under a canopy of `leaves` (m² per m²)
    /// that draws water through `roots`. Lakes give up `brine` times what
    /// fresh water would.
    pub fn drying(
        &self,
        geo: &Geometry,
        i: usize,
        potential: f64,
        brine: f64,
        (leaves, roots): (f64, Roots),
        dt: f64,
    ) -> Drying {
        let open = self.lake_share[i];
        let marsh = self.wetland[i];
        let dry = (1.0 - open - marsh).max(0.0);
        let cover = 1.0 - (-0.5 * leaves).exp();
        // Bare ground dries from its topsoil, ever more slowly.
        let bare = (1.0 - cover) * self.surface_wetness(i) * self.thawed_layers(i)[0];
        // Roots share their work out by how easily each layer gives up water,
        // and turn to the water table for what the soil can't give.
        let ease = self.ease(i);
        let pull = [roots.top * ease[0], roots.sub * ease[1]];
        let reach = pull[0] + pull[1];
        let met = (reach / ROOTS_COPE).min(1.0);
        let wanted = cover * CANOPY_BREATHES * roots.open;
        let from = |pull: f64| {
            if reach > 0.0 {
                wanted * met * pull / reach
            } else {
                0.0
            }
        };
        let marsh_breathes = (1.0 - cover) + cover * CANOPY_BREATHES;
        Drying {
            snow: 0.0,
            // Guard: a lake can't lose more than half its water in a step.
            lake: (potential * brine * open).min(0.5 * self.lake[i] / (geo.area[i] * dt)),
            marsh: potential * marsh * marsh_breathes,
            bare: potential * dry * bare,
            top: potential * dry * from(pull[0]),
            sub: potential * dry * from(pull[1]),
            tapped: potential * dry * wanted * roots.tap * (1.0 - met),
        }
    }

    /// The largest share of `drying` that the stores can supply over `dt`.
    pub fn supply(&self, i: usize, drying: &Drying, dt: f64) -> f64 {
        let limit = |store: f64, rate: f64| {
            if rate > 0.0 {
                store.max(0.0) / (rate * dt)
            } else {
                f64::INFINITY
            }
        };
        limit(self.topsoil[i], drying.bare + drying.top)
            .min(limit(self.subsoil[i], drying.sub))
            .min(limit(self.groundwater(i), drying.marsh + drying.tapped))
    }

    /// Takes `share` of `drying` out of the stores.
    pub fn dry(&mut self, geo: &Geometry, i: usize, drying: &Drying, share: f64, dt: f64) {
        let t = share * dt;
        self.lake[i] -= drying.lake * t * geo.area[i];
        self.topsoil[i] -= (drying.bare + drying.top) * t;
        self.subsoil[i] -= drying.sub * t;
        self.drawn[i] = [drying.top, drying.sub, drying.tapped].map(|rate| rate * share);
        self.dried[i] = drying.bare * share;
        self.water_table[i] += (drying.marsh + drying.tapped) * t / (YIELD * WATER);
    }

    /// Water reaching the ground of a cell (rain and meltwater, kg m⁻²) over
    /// `dt` seconds: some runs off, some soaks in, and what the soil can't
    /// hold recharges the groundwater, which in turn feeds the rivers.
    pub fn soak(&mut self, geo: &Geometry, i: usize, water: f64, leaves: f64, dt: f64) {
        let on_lake = water * self.lake_share[i];
        self.lake[i] += on_lake * geo.area[i];
        let landing = water - on_lake;
        let mut runs_off = 0.0;
        self.entered[i] = [0.0; 3];
        if landing > 0.0 {
            // Full ground takes in nothing more.
            let dry_land = (1.0 - self.lake_share[i]).max(1e-9);
            let saturated = (self.wetland[i] / dry_land).min(1.0);
            // Elsewhere the hardest showers outrun what the ground can take in.
            let cover = 1.0 - (-0.5 * leaves).exp();
            let mut intake = BARE_INTAKE + cover * (PLANTED_INTAKE - BARE_INTAKE);
            if self.frost[i] > 0.0 && self.thaw[i] < 0.05 {
                intake *= FROZEN_INTAKE;
            }
            let too_fast = (-STORM_SHARE * intake * dt / landing).exp();
            runs_off = landing * (saturated + (1.0 - saturated) * too_fast);
            let mut sinking = landing - runs_off;
            for (layer, (store, capacity)) in [
                (&mut self.topsoil[i], self.form.top_capacity[i]),
                (&mut self.subsoil[i], self.form.sub_capacity[i]),
            ]
            .into_iter()
            .enumerate()
            {
                self.entered[i][layer] = sinking / dt;
                let wet = if capacity > 0.0 {
                    (*store / capacity).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                let mut through = sinking * wet.powi(UNEVENNESS);
                *store += sinking - through;
                if *store > capacity {
                    through += *store - capacity;
                    *store = capacity;
                }
                sinking = through;
            }
            // Frozen ground below sends it sideways to the streams instead.
            let held_up = sinking * self.sealed(i);
            runs_off += held_up;
            sinking -= held_up;
            self.entered[i][2] = sinking / dt;
            self.water_table[i] -= sinking / (YIELD * WATER);
            if self.water_table[i] < 0.0 {
                // Full to the surface: the rest runs off.
                runs_off += -self.water_table[i] * YIELD * WATER;
                self.water_table[i] = 0.0;
            }
        }
        // Groundwater seeps out to the streams, the more slowly the deeper the
        // table lies: dz/dt = (D/ρY)·e^(−fz), solved exactly.
        let z = self.water_table[i];
        let pull = TIGHTENING * self.form.drainage[i] * dt / (YIELD * WATER);
        let fall = ((-TIGHTENING * z).exp() * pull).ln_1p() / TIGHTENING;
        self.water_table[i] = z + fall;
        let seeps = fall * YIELD * WATER;
        self.to_rivers[i] += runs_off + seeps;
        self.keep_means(i, runs_off + seeps, seeps, dt);
    }

    fn keep_means(&mut self, i: usize, runoff: f64, baseflow: f64, dt: f64) {
        let blend = dt / self.covered.max(dt);
        self.runoff[i] += (runoff / dt - self.runoff[i]) * blend;
        self.baseflow[i] += (baseflow / dt - self.baseflow[i]) * blend;
    }

    /// Starts a step of `dt` seconds: the yearly means cover at most `year`.
    pub fn begin(&mut self, dt: f64, year: f64) {
        self.covered = (self.covered + dt).min(year.max(dt));
    }

    /// Planet time the yearly means cover so far, s.
    pub fn covered(&self) -> f64 {
        self.covered
    }

    /// Notes what evaporated here, and what open water would have lost
    /// (evaporation less rain), kg m⁻² s⁻¹.
    pub fn note_losses(&mut self, i: usize, evaporated: f64, lake: f64, dt: f64) {
        let blend = dt / self.covered.max(dt);
        self.evaporated[i] += (evaporated - self.evaporated[i]) * blend;
        self.lake_loss[i] += (lake - self.lake_loss[i]) * blend;
    }

    /// Whether the ground is frozen the year round: seasonal frost never
    /// reaches as deep as `SEASONAL_FROST`.
    pub fn permafrost(&self, i: usize) -> bool {
        self.frost[i] > SEASONAL_FROST
    }

    /// Mean evaporation of about the last year, snow included, kg m⁻² s⁻¹.
    pub fn annual_evaporation(&self, i: usize) -> f64 {
        self.evaporated[i]
    }

    /// Moves `dt` seconds of water down the rivers, into and out of the lakes,
    /// and through the aquifers. Adds the water that reaches each cell of the
    /// sea to `sea`, kg.
    pub fn route(
        &mut self,
        geo: &Geometry,
        terrain: &Terrain,
        drainage: &Drainage,
        dt: f64,
        sea: &mut [f64],
    ) {
        self.seep(geo, terrain, dt, sea);
        let n = self.lake.len();
        let mut arriving = vec![0.0; n];
        for &c in &drainage.order {
            let i = c as usize;
            let inflow = arriving[i] + self.to_rivers[i] * geo.area[i];
            self.to_rivers[i] = 0.0;
            let h = self.form.hollow[i];
            let leaving = if h == NONE {
                let (stays, flows) = self.flow(i, self.channel[i] + inflow, dt);
                self.channel[i] = stays;
                flows
            } else {
                // Into the lake; its outlet comes last of all its cells.
                self.lake[i] += inflow + std::mem::take(&mut self.channel[i]);
                if self.form.hollows[h as usize].cells[0] == c {
                    self.settle_lake(geo, terrain, h as usize)
                } else {
                    0.0
                }
            };
            self.discharge[i] = leaving / dt / WATER;
            self.mean_discharge[i] +=
                (self.discharge[i] - self.mean_discharge[i]) * dt / self.covered.max(dt);
            match drainage.receiver[i] {
                Some(r) if terrain.is_ocean(r) => sea[r as usize] += leaving,
                Some(r) => arriving[r as usize] += leaving,
                // The lowest point of a world without a sea keeps its water.
                None => self.lake[i] += leaving,
            }
        }
        self.map_wetlands(terrain);
    }

    /// Splits `water` (kg) in a channel into what stays and what flows on in
    /// `dt` seconds. A river's flow grows with its cross-section A as
    /// Q = (A/κ)^1.25 (Manning's law with widths that follow √Q), solved
    /// implicitly so that a long step never drains more than there is.
    fn flow(&self, i: usize, water: f64, dt: f64) -> (f64, f64) {
        if water <= 0.0 {
            return (0.0, 0.0);
        }
        let (length, shape) = (self.form.river_length[i], self.form.river_shape[i]);
        let full = water / (WATER * length);
        // Newton from above on a convex function: it can't overshoot.
        let mut a = full;
        for _ in 0..12 {
            let q = (a / shape).powf(1.25);
            let excess = a + dt / length * q - full;
            let next = a - excess / (1.0 + dt / length * 1.25 * q / a);
            let done = (a - next).abs() < 1e-9 * full;
            a = next.max(0.0);
            if done || a == 0.0 {
                break;
            }
        }
        let stays = (a * WATER * length).clamp(0.0, water);
        (stays, water - stays)
    }

    /// Spreads a hollow's water over its cells at one level. Returns what
    /// spills over the rim, kg.
    fn settle_lake(&mut self, geo: &Geometry, terrain: &Terrain, h: usize) -> f64 {
        let hollow = &self.form.hollows[h];
        let mut water: f64 = hollow.cells.iter().map(|&c| self.lake[c as usize]).sum();
        let mut spill = 0.0;
        let mut level = hollow.rim;
        if hollow.rim.is_finite() {
            let most = self.form.volume(terrain, geo, hollow, hollow.rim);
            if water > most {
                spill = water - most;
                water = most;
            }
        }
        if spill == 0.0 {
            level = self.form.level(terrain, hollow, water, |l| {
                self.form.volume(terrain, geo, hollow, l)
            });
        }
        // Shared out in proportion, so that rounding loses nothing.
        let held = self.form.volume(terrain, geo, hollow, level).max(1e-9);
        for &c in &hollow.cells {
            let i = c as usize;
            let (share, depth) = self.form.flooded(terrain, c, level);
            self.lake[i] = depth * geo.area[i] * WATER * (water / held);
            self.lake_share[i] = share;
        }
        // Guard: a hollow too dry for the search to find any depth keeps its water.
        if held <= 1e-9 {
            self.lake[hollow.cells[0] as usize] += water;
        }
        spill
    }

    /// Groundwater creeping between cells, from high tables to low ones and
    /// into the sea, whose cells gain `sea`, kg.
    fn seep(&mut self, geo: &Geometry, terrain: &Terrain, dt: f64, sea: &mut [f64]) {
        let ocean = terrain.ocean_mask();
        let n = ocean.len();
        let head: Vec<f64> = (0..n)
            .map(|i| {
                if ocean[i] {
                    terrain.sea_level()
                } else {
                    terrain.elevation[i] - self.water_table[i]
                }
            })
            .collect();
        let mut gained = vec![0.0; n]; // kg
        for i in 0..n {
            if ocean[i] {
                continue;
            }
            for e in geo.edges(i) {
                let j = geo.neighbour[e];
                // Each cell gives to the lower ones beside it.
                if head[i] <= head[j] {
                    continue;
                }
                let ease = TRANSMISSIVITY * (-self.water_table[i] / SEEP_FADE).exp();
                let mass = WATER * ease * geo.conductance[e] * (head[i] - head[j]) * dt;
                gained[i] -= mass;
                if ocean[j] {
                    sea[j] += mass;
                } else {
                    gained[j] += mass;
                }
            }
        }
        for i in 0..n {
            if gained[i] == 0.0 {
                continue;
            }
            self.water_table[i] -= gained[i] / (geo.area[i] * YIELD * WATER);
            if self.water_table[i] < 0.0 {
                // Springs.
                self.to_rivers[i] += -self.water_table[i] * YIELD * WATER;
                self.water_table[i] = 0.0;
            }
        }
    }

    /// The share of each cell where the water table meets the surface.
    fn map_wetlands(&mut self, terrain: &Terrain) {
        for i in 0..self.wetland.len() {
            // Over frozen ground, water that can't drain stands where the soil
            // is full. Drier soil holds on to its water, so none stands there.
            let sealed = self.sealed(i);
            if sealed > 0.0 && self.freezing[i] {
                // Frozen bogs wait for the next thaw as they are.
                continue;
            }
            let mut wet = (-0.5 * TIGHTENING * self.water_table[i]).exp();
            if sealed > 0.0 {
                let full = self.soil_wetness(i).min(1.0).powi(UNEVENNESS);
                wet += sealed * (full.max(wet) - wet);
            }
            self.wetland[i] = if terrain.ocean_mask()[i] {
                0.0
            } else {
                LOW_GROUND * wet * (1.0 - self.lake_share[i])
            };
        }
    }

    /// Fills each hollow to the level at which its lake loses as much to the
    /// air as last year's runoff brings it, or to the rim, and the rivers to
    /// match. A new world's lakes start in balance instead of filling for
    /// centuries.
    pub fn fill_lakes(&mut self, geo: &Geometry, terrain: &Terrain, drainage: &Drainage) {
        let mut arriving = vec![0.0; self.lake.len()]; // kg s⁻¹
        for &c in &drainage.order {
            let i = c as usize;
            let h = self.form.hollow[i];
            let mut leaving = arriving[i] + self.runoff[i] * geo.area[i];
            if h != NONE {
                let hollow = &self.form.hollows[h as usize];
                if hollow.cells[0] != c {
                    // Gathered at the outlet, whose turn comes last.
                    arriving[hollow.cells[0] as usize] += leaving;
                    continue;
                }
                let loss = |level: f64| -> f64 {
                    hollow
                        .cells
                        .iter()
                        .map(|&c| {
                            let j = c as usize;
                            self.form.flooded(terrain, c, level).0
                                * geo.area[j]
                                * self.lake_loss[j].max(0.0)
                        })
                        .sum()
                };
                let level = if hollow.rim.is_finite() {
                    let level = self.form.level(terrain, hollow, leaving, loss);
                    leaving = (leaving - loss(level)).max(0.0);
                    level
                } else {
                    // Nothing leaves; at most, water covers the whole cell.
                    let i = hollow.cells[0] as usize;
                    let top = terrain.elevation[i] + 0.5 * self.form.spread[i];
                    let level = self.form.level(terrain, hollow, leaving, loss);
                    leaving = 0.0;
                    level.min(top)
                };
                for &c in &hollow.cells {
                    let (share, depth) = self.form.flooded(terrain, c, level);
                    self.lake_share[c as usize] = share;
                    self.lake[c as usize] = depth * geo.area[c as usize] * WATER;
                }
            }
            // Rivers start with the water they hold at their mean flow.
            self.mean_discharge[i] = leaving / WATER;
            self.discharge[i] = self.mean_discharge[i];
            if h == NONE {
                let section = self.form.river_shape[i] * self.discharge[i].max(0.0).powf(0.8);
                self.channel[i] = section * self.form.river_length[i] * WATER;
            }
            if let Some(r) = drainage.receiver[i] {
                arriving[r as usize] += leaving;
            }
        }
        self.map_wetlands(terrain);
    }

    /// Takes over the soils, water table and yearly means of a coarser map:
    /// `owner` gives the coarse cell of each cell, if it was land there.
    pub fn copy_from(&mut self, coarse: &LandWater, owner: impl Fn(usize) -> Option<usize>) {
        for i in 0..self.lake.len() {
            let Some(k) = owner(i) else { continue };
            self.topsoil[i] = self.form.top_capacity[i] * coarse.surface_wetness(k);
            self.subsoil[i] = self.form.sub_capacity[i] * coarse.soil_wetness(k);
            self.water_table[i] = coarse.water_table[k];
            self.frost[i] = coarse.frost[k];
            self.thaw[i] = coarse.thaw[k];
            self.freezing[i] = coarse.freezing[k];
            self.wetland[i] = coarse.wetland[k] * (1.0 - self.lake_share[i]);
            self.runoff[i] = coarse.runoff[k];
            self.baseflow[i] = coarse.baseflow[k];
            self.lake_loss[i] = coarse.lake_loss[k];
            self.evaporated[i] = coarse.evaporated[k];
            self.entered[i] = coarse.entered[k];
            self.drawn[i] = coarse.drawn[k];
            self.dried[i] = coarse.dried[k];
        }
        self.covered = coarse.covered;
    }

    /// Fits the water to cells whose areas grew by the factor `growth`. Depths
    /// of water stay as they were.
    pub(crate) fn resize(
        &mut self,
        grid: &GeodesicGrid,
        geo: &Geometry,
        terrain: &Terrain,
        drainage: &Drainage,
        growth: f64,
    ) {
        self.form = Landform::build(grid, geo, terrain, drainage);
        for store in [&mut self.channel, &mut self.lake] {
            store.iter_mut().for_each(|kg| *kg *= growth);
        }
    }

    /// Fits the water to changed ground. Land that sank gives all its water to
    /// the sea, and sea floor that rose comes up with its pores full of sea
    /// water. A hollow cut off from the sea keeps the water in it. Returns the
    /// water the sea gained, kg, and what each cell kept of it, kg.
    pub fn terrain_changed(
        &mut self,
        grid: &GeodesicGrid,
        geo: &Geometry,
        was_ocean: &[bool],
        old_level: f64,
        terrain: &Terrain,
        drainage: &Drainage,
    ) -> (f64, Vec<f64>) {
        let ocean = terrain.ocean_mask();
        let mut sea = 0.0;
        let mut kept = vec![0.0; ocean.len()];
        for i in 0..ocean.len() {
            if ocean[i] && !was_ocean[i] {
                sea += self.in_cell(geo, i);
                self.clear(i);
            }
        }
        self.form = Landform::build(grid, geo, terrain, drainage);
        for i in 0..ocean.len() {
            if ocean[i] {
                continue;
            }
            if was_ocean[i] {
                self.clear(i);
                self.topsoil[i] = self.form.top_capacity[i];
                self.subsoil[i] = self.form.sub_capacity[i];
                if self.form.hollow[i] != NONE {
                    let level = old_level.min(terrain.sea_level());
                    let (_, depth) = self.form.flooded(terrain, i as CellId, level);
                    kept[i] = depth * geo.area[i] * WATER;
                    self.lake[i] = kept[i];
                }
                sea -= self.in_cell(geo, i);
            }
            // Soil that thinned lets go of what it can no longer hold.
            for (store, capacity) in [
                (&mut self.topsoil[i], self.form.top_capacity[i]),
                (&mut self.subsoil[i], self.form.sub_capacity[i]),
            ] {
                if *store > capacity {
                    self.to_rivers[i] += *store - capacity;
                    *store = capacity;
                }
            }
            // A lake whose hollow is gone drains away.
            if self.form.hollow[i] == NONE {
                self.channel[i] += std::mem::take(&mut self.lake[i]);
                self.lake_share[i] = 0.0;
            }
        }
        // Lakes find their new level; whatever spills goes down the river.
        for h in 0..self.form.hollows.len() {
            let spill = self.settle_lake(geo, terrain, h);
            self.lake_spill(h, spill);
        }
        self.map_wetlands(terrain);
        (sea, kept)
    }

    /// Leaves a spill in the outlet's channel, to be carried on by the river.
    fn lake_spill(&mut self, h: usize, spill: f64) {
        let outlet = self.form.hollows[h].cells[0] as usize;
        self.channel[outlet] += spill;
    }

    /// Empties a cell's stores. Its ground water table is at the surface.
    fn clear(&mut self, i: usize) {
        for store in [
            &mut self.topsoil,
            &mut self.subsoil,
            &mut self.water_table,
            &mut self.frost,
            &mut self.thaw,
            &mut self.channel,
            &mut self.lake,
            &mut self.lake_share,
            &mut self.wetland,
            &mut self.discharge,
            &mut self.to_rivers,
            &mut self.runoff,
            &mut self.baseflow,
            &mut self.lake_loss,
            &mut self.evaporated,
            &mut self.mean_discharge,
        ] {
            store[i] = 0.0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_core::Rng;
    use dirtbox_core::consts::EARTH_RADIUS;

    const DAY: f64 = 86_400.0;
    const YEAR: f64 = 365.0 * DAY;

    /// An island continent sloping to the sea, with a bowl in the middle.
    struct Bench {
        geo: Geometry,
        terrain: Terrain,
        drainage: Drainage,
        water: LandWater,
        /// Water gained from rain less evaporation, and passed to the sea, kg.
        fallen: f64,
        sea: f64,
    }

    impl Bench {
        fn new(erosion: f64, bowl: f64) -> Self {
            let grid = GeodesicGrid::new(12);
            let geo = Geometry::new(&grid, EARTH_RADIUS);
            let elevation = grid
                .cells()
                .map(|c| {
                    let far = grid.position(c).z.acos(); // from the pole, radians
                    if far > 0.9 {
                        -3_000.0
                    } else {
                        let slope = 1_000.0 * (0.9 - far) + 20.0;
                        slope - bowl * (1.0 - far / 0.35).max(0.0)
                    }
                })
                .collect();
            let mut terrain = Terrain::from_elevation(&grid, elevation, 0.0);
            terrain.erosion.iter_mut().for_each(|e| *e = erosion);
            let drainage = Drainage::build(&grid, &terrain);
            let water = LandWater::new(&grid, &geo, &terrain, &drainage);
            Self {
                geo,
                terrain,
                drainage,
                water,
                fallen: 0.0,
                sea: 0.0,
            }
        }

        fn land(&self) -> impl Iterator<Item = usize> + '_ {
            (0..self.geo.cell_count()).filter(|&i| !self.terrain.ocean_mask()[i])
        }

        /// One day of `rain` and of air that would take `thirst` from open
        /// water, both mm.
        fn day(&mut self, rain: impl Fn(usize) -> f64, thirst: f64) {
            self.water.begin(DAY, YEAR);
            let canopy = (2.0, Roots::default());
            for i in self.land().collect::<Vec<_>>() {
                let drying = self
                    .water
                    .drying(&self.geo, i, thirst / DAY, 1.0, canopy, DAY);
                let share = self.water.supply(i, &drying, DAY).min(1.0);
                self.water.dry(&self.geo, i, &drying, share, DAY);
                let fell = rain(i);
                self.water.note_losses(i, 0.0, (thirst - fell) / DAY, DAY);
                self.water.soak(&self.geo, i, fell, 2.0, DAY);
                self.fallen += (fell - drying.total() * share * DAY) * self.geo.area[i];
            }
            let mut sea = vec![0.0; self.geo.cell_count()];
            self.water
                .route(&self.geo, &self.terrain, &self.drainage, DAY, &mut sea);
            self.sea += sea.iter().sum::<f64>();
        }

        fn discharge(&self) -> f64 {
            self.drainage
                .order
                .iter()
                .filter(|&&c| {
                    self.drainage.receiver[c as usize].is_some_and(|r| self.terrain.is_ocean(r))
                })
                .map(|&c| self.water.discharge[c as usize])
                .sum()
        }

        fn lakes(&self) -> f64 {
            self.water.lake.iter().sum()
        }
    }

    #[test]
    fn every_drop_is_accounted_for() {
        let mut b = Bench::new(2e-5, 800.0);
        let before = b.water.total(&b.geo);
        let mut rng = Rng::stream(1, 2, 3, 4);
        for d in 0..500 {
            let wet = rng.f64() * if d % 200 < 100 { 20.0 } else { 0.5 };
            b.day(|i| wet * (i % 7) as f64 / 3.0, 5.0);
        }
        let after = b.water.total(&b.geo);
        let moved = b.fallen - b.sea;
        assert!(b.sea > 0.0 && b.lakes() > 0.0);
        assert!(
            ((after - before) - moved).abs() < 1e-9 * before,
            "{} vs {moved}",
            after - before
        );
        for store in [
            &b.water.topsoil,
            &b.water.subsoil,
            &b.water.channel,
            &b.water.lake,
        ] {
            assert!(store.iter().all(|&x| x >= 0.0));
        }
    }

    #[test]
    fn lakes_overflow_in_wet_climates_and_shrink_in_dry_ones() {
        let lake = |rain: f64, thirst: f64| {
            let mut b = Bench::new(2e-5, 800.0);
            for _ in 0..3 * 365 {
                b.day(|_| rain, thirst);
            }
            // Deep bowls take decades to fill: skip to the balance.
            b.water.fill_lakes(&b.geo, &b.terrain, &b.drainage);
            let filled = b.lakes();
            for _ in 0..2 * 365 {
                b.day(|_| rain, thirst);
            }
            // The balance holds.
            assert!(
                (b.lakes() / filled - 1.0).abs() < 0.15,
                "{filled:e} → {:e}",
                b.lakes()
            );
            let hollow = &b.water.form.hollows[0];
            let full = b.water.form.volume(&b.terrain, &b.geo, hollow, hollow.rim);
            b.lakes() / full
        };
        let (wet, dry) = (lake(4.0, 2.0), lake(1.0, 6.0));
        assert!(wet > 0.99, "a wet basin fills to its rim: {wet}");
        assert!((0.0..0.4).contains(&dry), "a dry basin stays low: {dry}");
    }

    #[test]
    fn groundwater_keeps_rivers_running_through_the_dry_season() {
        let mut b = Bench::new(2e-5, 0.0);
        for d in 0..4 * 365 {
            b.day(|_| if d % 365 < 120 { 8.0 } else { 0.0 }, 3.0);
        }
        // The last rain fell eight months ago.
        let low = b.discharge();
        for _ in 0..120 {
            b.day(|_| 8.0, 3.0);
        }
        let high = b.discharge();
        assert!(low > 0.01 * high, "{low} vs {high}");
        // Without any for five years, they run nearly dry.
        for _ in 0..5 * 365 {
            b.day(|_| 0.0, 3.0);
        }
        assert!(b.discharge() < 0.25 * low, "{}", b.discharge());
    }

    #[test]
    fn flat_wet_lowlands_are_rich_in_wetland() {
        let share = |erosion: f64, rain: f64| {
            let mut b = Bench::new(erosion, 0.0);
            for _ in 0..3 * 365 {
                b.day(|_| rain, 2.0);
            }
            let land: Vec<usize> = b.land().collect();
            land.iter().map(|&i| b.water.wetland[i]).sum::<f64>() / land.len() as f64
        };
        let (flat, steep, dry) = (share(1e-6, 5.0), share(3e-4, 5.0), share(1e-6, 0.8));
        assert!(flat > 0.15, "{flat}");
        assert!(steep < 0.3 * flat, "{steep} vs {flat}");
        assert!(dry < 0.3 * flat, "{dry} vs {flat}");
    }

    #[test]
    fn permafrost_outlasts_cold_summers_and_makes_bogs() {
        // Twenty years of seasons, ±15 K around `mean`. Returns the deepest
        // frost and thaw of the last year, and the wetland of its summer.
        let run = |mean: f64, rain: f64| {
            let mut b = Bench::new(2e-5, 0.0);
            let i = b.land().next().unwrap();
            let (mut frost, mut thaw, mut wet) = (0.0f64, 0.0f64, 0.0);
            for d in 0..20 * 365 {
                let celsius = mean + 15.0 * (d as f64 / 365.0 * std::f64::consts::TAU).sin();
                let snow = if celsius < 0.0 { 60.0 } else { 0.0 };
                for j in b.land().collect::<Vec<_>>() {
                    b.water.freeze(j, celsius, snow, DAY);
                }
                b.day(|_| if celsius > 0.0 { rain } else { 0.0 }, 1.0);
                if d >= 19 * 365 {
                    frost = frost.max(b.water.frost[i]);
                    thaw = thaw.max(b.water.thaw[i]);
                    if d % 365 == 130 {
                        wet = b.water.wetland[i];
                    }
                }
            }
            let left = b.water.frost[i];
            (frost, thaw, wet, left)
        };
        let (frost, thaw, bog, _) = run(-6.0, 2.0);
        assert!(frost > 3.0, "{frost} m");
        assert!((0.4..2.5).contains(&thaw), "active layer {thaw} m");
        let (mild_frost, _, mild, _) = run(6.0, 2.0);
        assert!((0.1..2.0).contains(&mild_frost), "{mild_frost} m");
        assert!(bog > 1.5 * mild, "{bog} vs {mild}");
        assert_eq!(run(18.0, 2.0).0, 0.0);
        // Frozen ground can't make a bog out of a desert.
        let dry = run(-6.0, 0.1).2;
        assert!(dry < 0.2 * bog, "{dry} vs {bog}");
    }

    #[test]
    fn a_river_flows_at_a_walking_pace() {
        let b = Bench::new(2e-5, 0.0);
        let i = b.land().next().unwrap();
        // A steady flow of 2,000 m³/s: how much water does it take?
        let inflow = 2_000.0 * WATER * DAY;
        let mut held = 0.0;
        for _ in 0..100 {
            held = b.water.flow(i, held + inflow, DAY).0;
        }
        let time = held / (2_000.0 * WATER);
        let speed = b.water.form.river_length[i] / time;
        assert!((0.3..3.0).contains(&speed), "{speed} m/s");
        // It looks the same from its bank.
        let mut b = b;
        b.water.discharge[i] = 2_000.0;
        let river = b.water.river(i);
        assert!((river.speed / speed - 1.0).abs() < 0.05, "{river:?}");
        assert!((200.0..500.0).contains(&river.width), "{river:?}");
        assert!((1.0..15.0).contains(&river.depth), "{river:?}");
    }
}
