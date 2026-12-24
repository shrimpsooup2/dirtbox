//! Snow and glaciers on land (design §4.10).
//!
//! **Snow** lies on three bands of each cell's ground: its valleys, slopes and
//! peaks, colder the higher they are. So a mountain cell keeps snow on its
//! peaks while its valleys are green, and melts it over a whole spring.
//!
//! **Glaciers** are snow that outlasted its summers. They cover the highest
//! ground first and reach down into warmer bands as they grow, until melting
//! there balances the snow that falls above. Ice also flows from cell to cell
//! by Glen's law (the shallow-ice flux, ∝ H⁵·slope³) and calves where it meets
//! the sea.
//!
//! Ice sheets take tens of thousands of years to grow, so ice runs on the
//! geologic clock: while one planet year of weather passes, `pace` years of ice
//! do. In the extra years each glacier gains or loses what it did on average
//! over the last year. That water comes from the sea or goes to it, so that
//! the sum stays exact.

use dirtbox_core::consts::{FREEZING_FRESH, LATENT_FUSION};
use dirtbox_planet::Terrain;

use crate::transport::Geometry;

/// Bands of equal area, from low to high.
pub const BANDS: usize = 3;
/// Mean height of each band over the cell's mean, as a share of its spread.
const BAND_HEIGHT: [f64; BANDS] = [-1.0 / 3.0, 0.0, 1.0 / 3.0];
/// Snow deeper than this packs into ice, kg m⁻².
const FIRN: f64 = 500.0;
/// Density of glacier ice, kg m⁻³.
const GLACIER_DENSITY: f64 = 917.0;
/// Ice thick enough on average to bury its whole cell, m. Less of it covers a
/// share of the cell, by the volume–area law of glaciers (Bahr et al. 1997).
const BURIES: f64 = 200.0;
const VOLUME_AREA: f64 = 0.73;
/// Height an ice sheet adds, per metre of ice: the rest sinks into the mantle.
const STANDS: f64 = 0.72;
/// Glen's flow: 2A(ρg)³/5 at Earth's gravity with A = 2.4·10⁻²⁴ Pa⁻³ s⁻¹ for
/// ice near melting (Cuffey & Paterson 2010), times 5 for beds that slide and
/// ice that has learned to flow, as ice-sheet models need, m⁻³ s⁻¹.
const FLOW: f64 = 3.5e-12;

/// Snow and ice on the land of every cell.
pub struct Glaciers {
    /// Snow on each band, kg per m² of the band.
    pub snow: Vec<[f64; BANDS]>,
    /// Glacier ice, kg per m² of the cell.
    pub ice: Vec<f64>,
    /// What each glacier gained (from snow) less what melted since the last
    /// step, kg m⁻², and the mean of that over about a year, kg m⁻² s⁻¹.
    gained: Vec<f64>,
    pub balance: Vec<f64>,
}

/// Share of a cell under glaciers holding `ice` kg/m² on average.
fn covered(ice: f64) -> f64 {
    let thickness = ice / GLACIER_DENSITY;
    if thickness <= 0.0 {
        0.0
    } else {
        (thickness / BURIES).powf(VOLUME_AREA).min(1.0)
    }
}

/// Height that `ice` kg/m² adds to the ground, m.
pub fn height(ice: f64) -> f64 {
    STANDS * ice / GLACIER_DENSITY
}

impl Glaciers {
    pub fn new(cells: usize) -> Self {
        Self {
            snow: vec![[0.0; BANDS]; cells],
            ice: vec![0.0; cells],
            gained: vec![0.0; cells],
            balance: vec![0.0; cells],
        }
    }

    /// Mean snow of a cell, kg m⁻².
    pub fn mean_snow(&self, i: usize) -> f64 {
        self.snow[i].iter().sum::<f64>() / BANDS as f64
    }

    /// Share of a cell under glaciers, 0–1.
    pub fn share(&self, i: usize) -> f64 {
        covered(self.ice[i])
    }

    /// Mean thickness of a cell's glaciers where they lie, m.
    pub fn thickness(&self, i: usize) -> f64 {
        self.ice[i] / GLACIER_DENSITY / self.share(i).max(1e-9)
    }

    /// Share of a cell under more than `depth` kg/m² of snow (less, in part).
    pub fn snow_cover(&self, i: usize, depth: f64) -> f64 {
        self.snow[i]
            .iter()
            .map(|s| (s / depth).clamp(0.0, 1.0))
            .sum::<f64>()
            / BANDS as f64
    }

    /// Water held as snow and ice in a cell, kg m⁻².
    pub fn water(&self, i: usize) -> f64 {
        self.mean_snow(i) + self.ice[i]
    }

    /// Takes all snow and ice off a cell.
    pub fn clear(&mut self, i: usize) {
        self.snow[i] = [0.0; BANDS];
        self.ice[i] = 0.0;
        self.gained[i] = 0.0;
        self.balance[i] = 0.0;
    }

    /// Lays the snow and ice of cell `k` of another map on cell `i`.
    pub fn copy_from(&mut self, i: usize, other: &Glaciers, k: usize) {
        self.snow[i] = other.snow[k];
        self.ice[i] = other.ice[k];
        self.balance[i] = other.balance[k];
    }

    /// Lets `amount` kg/m² fall on a cell whose mean ground is at `t` K and
    /// whose air cools by `chill` K from its lowest ground to its highest.
    /// Returns the part that fell as rain.
    pub fn fall(&mut self, i: usize, amount: f64, t: f64, chill: f64) -> f64 {
        let mut rain = 0.0;
        for (snow, h) in self.snow[i].iter_mut().zip(BAND_HEIGHT) {
            if t - chill * h < FREEZING_FRESH {
                *snow += amount;
            } else {
                rain += amount / BANDS as f64;
            }
        }
        rain
    }

    /// Takes `amount` kg per m² of the cell from its snow (sublimation).
    pub fn sublimate(&mut self, i: usize, amount: f64) {
        let mean = self.mean_snow(i);
        if mean > 0.0 {
            let keep = (1.0 - amount / mean).max(0.0);
            self.snow[i].iter_mut().for_each(|s| *s *= keep);
        }
    }

    /// Melts snow, and glaciers laid bare, with the heat above freezing in a
    /// surface layer of `capacity` J m⁻² K⁻¹ at `t`, which cools accordingly.
    /// Returns the meltwater, kg per m² of the cell.
    pub fn melt(&mut self, i: usize, t: &mut f64, chill: f64, capacity: f64) -> f64 {
        let mut water = 0.0;
        let share = self.share(i);
        for b in 0..BANDS {
            let warm = *t - chill * BAND_HEIGHT[b] - FREEZING_FRESH;
            if warm <= 0.0 {
                continue;
            }
            let could = capacity * warm / LATENT_FUSION;
            let snow = could.min(self.snow[i][b]);
            self.snow[i][b] -= snow;
            // Glaciers fill the bands from the top down.
            let above = (BANDS - 1 - b) as f64;
            let cover = (share * BANDS as f64 - above).clamp(0.0, 1.0);
            let bare = if self.snow[i][b] <= 0.0 { cover } else { 0.0 };
            let ice = ((could - snow) * bare / BANDS as f64).min(self.ice[i]);
            self.ice[i] -= ice;
            self.gained[i] -= ice;
            let melted = snow / BANDS as f64 + ice;
            water += melted;
            *t -= melted * LATENT_FUSION / capacity;
        }
        water
    }

    /// Packs deep snow into glacier ice.
    pub fn pack(&mut self, i: usize) {
        for snow in &mut self.snow[i] {
            let excess = (*snow - FIRN).max(0.0);
            *snow -= excess;
            self.ice[i] += excess / BANDS as f64;
            self.gained[i] += excess / BANDS as f64;
        }
    }

    /// Ends a step of `dt` seconds: folds what each glacier gained into its
    /// yearly mean, which covers `covered` seconds so far.
    pub fn keep_means(&mut self, dt: f64, covered: f64) {
        for (mean, gained) in self.balance.iter_mut().zip(&mut self.gained) {
            *mean += (*gained / dt - *mean) * dt / covered.max(dt);
            *gained = 0.0;
        }
    }

    /// Lives through `years` seconds beyond those of the weather, in which the
    /// glacier of cell `i` gains or loses as much as in the last year. Returns
    /// the water taken from the sea (negative if given), kg per m² of the
    /// cell; at most `most`.
    pub fn hasten(&mut self, i: usize, years: f64, most: f64) -> f64 {
        let extra = (self.balance[i] * years).min(most).max(-self.ice[i]);
        self.ice[i] += extra;
        extra
    }

    /// Lets the ice flow for `dt` seconds of its own time under `gravity`
    /// (relative to Earth's). Returns the ice that calved into each cell of
    /// the sea, kg.
    pub fn flow(&mut self, geo: &Geometry, terrain: &Terrain, gravity: f64, dt: f64) -> Vec<f64> {
        let n = self.ice.len();
        let ocean = terrain.ocean_mask();
        let mut calved = vec![0.0; n];
        let icy: Vec<usize> = (0..n).filter(|&i| !ocean[i] && self.ice[i] > 1.0).collect();
        if icy.is_empty() {
            return calved;
        }
        let strength = FLOW * gravity.powi(3);
        let surface = |ice: &[f64], i: usize| {
            if ocean[i] {
                terrain.sea_level()
            } else {
                terrain.elevation[i] + height(ice[i])
            }
        };
        let spread = |ice: &[f64], i: usize, e: usize| {
            let j = geo.neighbour[e];
            let thick = 0.5 * (ice[i] + ice[j]) / GLACIER_DENSITY;
            let distance = geo.edge_length[e] / geo.conductance[e];
            let slope = (surface(ice, i) - surface(ice, j)) / distance;
            (slope, strength * thick.powi(5) * slope * slope)
        };
        // Substeps for the fastest-spreading ice (guard: at most 40; beyond
        // that, the limit on what a cell gives keeps it stable).
        let mut worst: f64 = 0.0;
        for &i in &icy {
            for e in geo.edges(i) {
                let (slope, d) = spread(&self.ice, i, e);
                if slope > 0.0 {
                    worst = worst.max(d * geo.conductance[e] / geo.area[i]);
                }
            }
        }
        let steps = ((worst * dt / 0.1).ceil()).clamp(1.0, 40.0);
        let h = dt / steps;
        let mut moved = vec![0.0; n]; // kg
        for _ in 0..steps as usize {
            moved.fill(0.0);
            for i in 0..n {
                if ocean[i] || self.ice[i] <= 1.0 {
                    continue;
                }
                let mut gives = 0.0;
                let mut flux = [0.0; 6];
                for (k, e) in geo.edges(i).enumerate() {
                    let (slope, d) = spread(&self.ice, i, e);
                    if slope > 0.0 {
                        flux[k] = GLACIER_DENSITY * d * slope * geo.edge_length[e] * h;
                        gives += flux[k];
                    }
                }
                if gives <= 0.0 {
                    continue;
                }
                let has = self.ice[i] * geo.area[i];
                let keep = (0.3 * has / gives).min(1.0);
                for (k, e) in geo.edges(i).enumerate() {
                    let j = geo.neighbour[e];
                    let mass = flux[k] * keep;
                    moved[i] -= mass;
                    if ocean[j] {
                        calved[j] += mass;
                    } else {
                        moved[j] += mass;
                    }
                }
            }
            for i in 0..n {
                self.ice[i] += moved[i] / geo.area[i];
            }
        }
        calved
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_core::consts::EARTH_RADIUS;
    use dirtbox_grid::GeodesicGrid;

    /// A round continent at the pole, 2,000 km in radius.
    fn cap() -> (GeodesicGrid, Geometry, Terrain) {
        let grid = GeodesicGrid::new(24);
        let geo = Geometry::new(&grid, EARTH_RADIUS);
        let elevation = grid
            .cells()
            .map(|c| {
                let far = grid.position(c).z.acos() * EARTH_RADIUS;
                if far < 2.0e6 { 200.0 } else { -500.0 }
            })
            .collect();
        let terrain = Terrain::from_elevation(&grid, elevation, 0.0);
        (grid, geo, terrain)
    }

    #[test]
    fn an_ice_sheet_grows_as_thick_as_antarctica() {
        let (grid, geo, terrain) = cap();
        let mut g = Glaciers::new(grid.cell_count());
        let year = 3.156e7;
        let (mut fallen, mut calved) = (0.0, 0.0);
        // 60,000 years of 150 mm a year.
        for _ in 0..3_000 {
            for i in 0..grid.cell_count() {
                if !terrain.ocean_mask()[i] {
                    g.ice[i] += 150.0 * 20.0;
                    fallen += 150.0 * 20.0 * geo.area[i];
                }
            }
            calved += g.flow(&geo, &terrain, 1.0, 20.0 * year).iter().sum::<f64>();
        }
        let held: f64 = (0..grid.cell_count()).map(|i| g.ice[i] * geo.area[i]).sum();
        assert!(((held + calved) / fallen - 1.0).abs() < 1e-9);
        let pole = grid.locate(dirtbox_core::Vec3::new(0.0, 0.0, 1.0)) as usize;
        let thick = g.ice[pole] / GLACIER_DENSITY;
        assert!((2_500.0..5_500.0).contains(&thick), "{thick} m");
        // In balance, the sea takes nearly all that falls.
        assert!(calved > 0.5 * fallen, "{}", calved / fallen);
    }

    #[test]
    fn peaks_keep_snow_that_valleys_lose() {
        let mut g = Glaciers::new(1);
        // 15 K between the valley floor and the peaks; +2 °C on average.
        let rain = g.fall(0, 30.0, 275.15, 15.0);
        assert!((rain - 20.0).abs() < 1e-9, "{rain}");
        assert_eq!(g.snow[0], [0.0, 0.0, 30.0]);
        // A warm day melts it slowly, and the heat it takes is booked.
        let mut t = 281.0;
        let melt = g.melt(0, &mut t, 15.0, 1.0e6);
        assert!(melt > 0.0 && t < 281.0);
        let heat = melt * LATENT_FUSION;
        assert!((heat - (281.0 - t) * 1.0e6).abs() < 1e-3);
    }

    #[test]
    fn glaciers_reach_down_until_melting_balances_snowfall() {
        // Snow falls all year on the peaks (−3 °C); the slopes are at +2 °C.
        let run = |mean: f64| {
            let mut g = Glaciers::new(1);
            for _ in 0..60_000 {
                g.fall(0, 4.0, mean, 15.0);
                let mut t = mean;
                g.melt(0, &mut t, 15.0, 1.0e6);
                g.pack(0);
            }
            g.share(0)
        };
        let (cool, warm) = (run(275.15), run(277.15));
        assert!((0.33..0.95).contains(&cool), "{cool}");
        assert!(warm < cool, "warmth shrinks glaciers: {warm} vs {cool}");
    }
}
