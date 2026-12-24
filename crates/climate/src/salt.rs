//! Salt (design §4.10): out of rock, down the rivers, and into the sea or the
//! lakes that no river leaves.
//!
//! - **Rock and rain** give each cell's ground water its salt. Where little
//!   water drains away, what does is saltier.
//! - **Lakes** keep the salt that evaporating water leaves behind. One that
//!   overflows stays fresh; one that doesn't grows saltier until its salt
//!   crusts out, or is buried with brine in the mud of its bed as fast as it
//!   comes. When its water goes, a salt flat stays.
//! - **Seas** each hold their own salt. At their surface, rain and rivers
//!   freshen the water, while evaporation and freezing leave it saltier.
//!   Currents and slow mixing with the deep even it out.
//!
//! Lakes and seas take thousands to millions of years to salt up, so salt runs
//! on the geologic clock (as ice does), with the water flows of the last year.
//! The sea's surface answers within months, so it runs with the weather.
//!
//! Every kilogram is accounted for: [`Salt::total`] never changes, except by
//! the player's hand.

use dirtbox_core::consts::{FREEZING_FRESH, SEA_WATER_DENSITY};
use dirtbox_planet::{Drainage, EARTH_EROSION, Terrain};

use crate::land::LandWater;
use crate::transport::{Geometry, diffuse_implicit_limited};

/// Length of a year on Earth, s, in which geologic rates are given.
const YEAR: f64 = 3.155_76e7;

/// Salinity of Earth's sea, kg of salt per kg of sea water.
pub const EARTH_SALINITY: f64 = 0.035;
/// Most salt that a kilogram of brine holds, kg; more crusts out.
pub const SATURATED: f64 = 0.26;

/// Salt that ground water picks up when it lingers long among average rock at
/// 15 °C, kg/kg, and the drainage (m per year) above which it leaves too soon
/// to do so (Maher & Chamberlain 2014). Earth's rivers then carry ~35 mg/L of
/// the salts that stay dissolved in the sea: sodium, chloride, sulphate and
/// magnesium. (Lime, their main load, settles out again.)
const GROUND_SALT: f64 = 3.5e-4;
const LINGERS: f64 = 0.1;
/// Sea spray in rain over land, kg/kg, under a sea as salty as Earth's.
const SPRAY: f64 = 3.0e-6;
/// Brine buried in the mud of a lake bed, kg of water per m² per year: mud half
/// full of brine, settling at 1 mm a year.
const BURIED_BRINE: f64 = 0.5;
/// Time in which hot young sea floor, mud and salt pans take up the salt of a
/// sea on a planet as lively as Earth, years. This balances Earth's rivers.
const SEA_FLOOR_TAKES: f64 = 4.4e7;

/// Depth of the sea's surface layer, m: the one that holds its summer heat.
const SURFACE_LAYER: f64 = 50.0;
/// How fast it mixes with the deep sea, m s⁻¹ (20 m a year).
const WELLING: f64 = 6.3e-7;
/// Straits too narrow for the map, which join small seas to the largest: their
/// width and depth, m.
const STRAIT_WIDTH: f64 = 5.0e3;
const STRAIT_DEPTH: f64 = 50.0;
/// How much salt makes water denser, per kg/kg.
const HALINE_CONTRACTION: f64 = 0.77;
/// How far salt lowers the freezing point, K per kg/kg.
const FREEZING_FALLS: f64 = 51.4;

const NONE: u32 = u32::MAX;

/// A body of sea water.
#[derive(Clone, Copy, Debug, Default)]
pub struct Sea {
    /// Salt dissolved in it, kg.
    pub salt: f64,
    /// Mass of its water with the salt, kg.
    pub water: f64,
}

impl Sea {
    /// Mean salinity, kg/kg.
    pub fn salinity(&self) -> f64 {
        self.salt / self.water.max(1.0)
    }
}

/// Salt in the waters of the planet.
pub struct Salt {
    /// Salt in the lakes of each cell, dissolved or crusted out, kg.
    pub lake: Vec<f64>,
    /// Salinity of each cell's lakes, of its ground water and streams, and of
    /// the river that leaves it, kg/kg.
    pub lake_salinity: Vec<f64>,
    pub ground: Vec<f64>,
    pub river: Vec<f64>,
    /// The planet's seas, and the one each cell lies in.
    pub seas: Vec<Sea>,
    sea_of: Vec<u32>,
    /// Depth of each sea cell's surface layer, m.
    layer: Vec<f64>,
    /// Salt in the surface layer beyond the mean salinity of its sea, kg m⁻².
    excess: Vec<f64>,
    /// Salt that went back into rock less what came out, kg.
    rock: f64,
    /// Since the last step, kg m⁻²: fresh water that each sea cell gained, and
    /// rain and snow on each land cell.
    pub(crate) fresh: Vec<f64>,
    /// Yearly mean of the same, kg m⁻² s⁻¹.
    gain: Vec<f64>,
}

/// Salinity of `water` kg of pure water holding `salt` kg, kg/kg.
fn salinity(salt: f64, water: f64) -> f64 {
    if salt <= 0.0 {
        0.0
    } else {
        (salt / (salt + water.max(0.0))).min(SATURATED)
    }
}

/// Temperature at which water of some salinity freezes, K.
pub fn freezing(salinity: f64) -> f64 {
    FREEZING_FRESH - FREEZING_FALLS * salinity
}

/// How readily water leaves a brine, relative to fresh water, 0–1.
fn activity(salinity: f64) -> f64 {
    1.0 - 0.54 * salinity - 1.6 * salinity * salinity
}

/// What evaporates from a brine, relative to fresh water, into air of relative
/// humidity `rh`.
pub fn brine_evaporates(salinity: f64, rh: f64) -> f64 {
    ((activity(salinity) - rh) / (1.0 - rh).max(1e-6)).clamp(0.0, 1.0)
}

/// The same relative to Earth's sea, to which the evaporation law was fitted.
pub fn sea_evaporates(salinity: f64, rh: f64) -> f64 {
    let easier = activity(salinity) - activity(EARTH_SALINITY);
    (1.0 + easier / (1.0 - rh).max(0.05)).max(0.0)
}

/// What the land gives the rivers their salt with.
pub struct Ground<'a> {
    pub temperature: &'a [f64],
    /// Vigour of the planet's plates, relative to Earth's.
    pub activity: f64,
    /// Gravity, m s⁻².
    pub gravity: f64,
}

impl Salt {
    /// Salt for a new world whose seas start at `salinity`.
    pub fn new(geo: &Geometry, terrain: &Terrain, salinity: f64) -> Self {
        let n = geo.cell_count();
        let mut salt = Self {
            lake: vec![0.0; n],
            lake_salinity: vec![0.0; n],
            ground: vec![0.0; n],
            river: vec![0.0; n],
            seas: Vec::new(),
            sea_of: vec![NONE; n],
            layer: vec![0.0; n],
            excess: vec![0.0; n],
            rock: 0.0,
            fresh: vec![0.0; n],
            gain: vec![0.0; n],
        };
        salt.map_seas(geo, terrain);
        for sea in &mut salt.seas {
            sea.salt = salinity * sea.water;
        }
        salt
    }

    /// Salt in lakes, seas and (relative to the start) rock, kg.
    pub fn total(&self) -> f64 {
        self.lake.iter().sum::<f64>() + self.seas.iter().map(|s| s.salt).sum::<f64>() + self.rock
    }

    /// Salinity of the sea's surface in a cell, kg/kg.
    pub fn sea_surface(&self, i: usize) -> f64 {
        match self.seas.get(self.sea_of[i] as usize) {
            Some(sea) => {
                let extra = self.excess[i] / (self.layer[i] * SEA_WATER_DENSITY);
                (sea.salinity() + extra).clamp(0.0, SATURATED)
            }
            None => 0.0,
        }
    }

    /// Salinity of the deep water of a cell's sea, kg/kg.
    pub fn sea_mean(&self, i: usize) -> f64 {
        self.seas
            .get(self.sea_of[i] as usize)
            .map_or(0.0, Sea::salinity)
    }

    /// Temperature at which a cell's sea freezes, K.
    pub fn freezing(&self, i: usize) -> f64 {
        freezing(self.sea_surface(i))
    }

    /// Salt crusted out on the lake beds of a cell, kg.
    pub fn crust(&self, water: f64, i: usize) -> f64 {
        (self.lake[i] - water * SATURATED / (1.0 - SATURATED)).max(0.0)
    }

    /// The largest sea, if there is any.
    fn main_sea(&self) -> Option<usize> {
        (0..self.seas.len()).max_by(|&a, &b| self.seas[a].water.total_cmp(&self.seas[b].water))
    }

    /// Finds the seas and the water in each. Their salt is left at zero.
    fn map_seas(&mut self, geo: &Geometry, terrain: &Terrain) {
        let ocean = terrain.ocean_mask();
        self.seas.clear();
        self.sea_of.fill(NONE);
        for start in 0..ocean.len() {
            if !ocean[start] || self.sea_of[start] != NONE {
                continue;
            }
            let id = self.seas.len() as u32;
            let mut sea = Sea::default();
            let mut reached = vec![start];
            self.sea_of[start] = id;
            while let Some(i) = reached.pop() {
                let depth = (terrain.sea_level() - terrain.elevation[i]).max(1.0);
                self.layer[i] = depth.min(SURFACE_LAYER);
                sea.water += depth * geo.area[i] * SEA_WATER_DENSITY;
                for e in geo.edges(i) {
                    let j = geo.neighbour[e];
                    if ocean[j] && self.sea_of[j] == NONE {
                        self.sea_of[j] = id;
                        reached.push(j);
                    }
                }
            }
            self.seas.push(sea);
        }
    }

    /// Lets the sea's surface answer to the fresh water of the last `dt`
    /// seconds, and folds that and the land's rain into the yearly means, which
    /// cover `covered` seconds so far. `spread` is the diffusivity of the sea's
    /// currents, m² s⁻¹.
    pub fn stir(&mut self, geo: &Geometry, spread: f64, dt: f64, covered: f64) {
        let n = self.lake.len();
        let blend = dt / covered.max(dt);
        for i in 0..n {
            let fresh = std::mem::take(&mut self.fresh[i]);
            self.gain[i] += (fresh / dt - self.gain[i]) * blend;
            if self.sea_of[i] == NONE {
                self.excess[i] = 0.0;
                continue;
            }
            // Fresh water dilutes the layer, whose bottom water sinks away;
            // what evaporates or freezes is replaced from below.
            let mass = self.layer[i] * SEA_WATER_DENSITY;
            let mean = self.sea_mean(i);
            if fresh > 0.0 {
                let held = (mean * mass + self.excess[i]) * (-fresh / mass).exp();
                self.excess[i] = held - mean * mass;
            } else {
                self.excess[i] -= mean * fresh;
            }
            if self.layer[i] >= SURFACE_LAYER {
                self.excess[i] *= (-WELLING * dt / SURFACE_LAYER).exp();
            }
        }
        // Currents and eddies.
        let capacity: Vec<f64> = (0..n)
            .map(|i| {
                if self.sea_of[i] == NONE {
                    1.0
                } else {
                    self.layer[i] * SEA_WATER_DENSITY
                }
            })
            .collect();
        let conductance: Vec<f64> = (0..n)
            .flat_map(|i| {
                let (layer, sea_of) = (&self.layer, &self.sea_of);
                geo.edges(i).map(move |e| {
                    let j = geo.neighbour[e];
                    if sea_of[i] == NONE || sea_of[j] == NONE {
                        0.0
                    } else {
                        spread * SEA_WATER_DENSITY * layer[i].min(layer[j]) * geo.conductance[e]
                    }
                })
            })
            .collect();
        let mut extra: Vec<f64> = (0..n).map(|i| self.excess[i] / capacity[i]).collect();
        diffuse_implicit_limited(geo, &mut extra, &capacity, &conductance, 1.0, dt, 200);
        // What the surface of a sea has too much of, its deep water has too
        // little of: excess is counted from the mean of the whole sea.
        let mut off = vec![0.0; self.seas.len()];
        for i in 0..n {
            if let Some(o) = off.get_mut(self.sea_of[i] as usize) {
                *o += extra[i] * capacity[i] * geo.area[i];
            }
        }
        for i in 0..n {
            if let Some(o) = off.get(self.sea_of[i] as usize) {
                let shift = o / self.seas[self.sea_of[i] as usize].water;
                self.excess[i] = (extra[i] - shift) * capacity[i];
            }
        }
    }

    /// Moves salt for `dt` seconds of the geologic clock, with the water flows
    /// of the last year: from rock and rain to the rivers, and on to lakes and
    /// seas.
    pub fn carry(
        &mut self,
        geo: &Geometry,
        terrain: &Terrain,
        drainage: &Drainage,
        land: &LandWater,
        ground: &Ground,
        dt: f64,
    ) {
        let n = self.lake.len();
        let main = self.main_sea();
        let spray = main.map_or(0.0, |m| SPRAY * self.seas[m].salinity() / EARTH_SALINITY);
        let mut arriving = vec![0.0; n]; // kg s⁻¹
        let mut reaches_sea = vec![0.0; self.seas.len()];
        let mut from_spray = 0.0;
        for &c in &drainage.order {
            let i = c as usize;
            let drains = land.annual_runoff(i).max(0.0); // kg m⁻² s⁻¹
            let warmth = (0.09 * (ground.temperature[i] - 288.0)).exp().min(3.0);
            // Fresh rock laid bare by erosion gives more than spent soil.
            let bare = terrain.erosion[i] / (terrain.erosion[i] + EARTH_EROSION) * 2.0;
            let years_drainage = drains * YEAR / 1_000.0;
            let lingers = GROUND_SALT * warmth * bare / (1.0 + years_drainage / LINGERS);
            let sprayed = spray * self.gain[i].max(0.0);
            // Water that drains slowly away carries all the spray of its rain.
            let dissolved = if drains > 0.0 {
                (lingers + sprayed / drains).min(SATURATED)
            } else {
                0.0
            };
            self.ground[i] = dissolved;
            let load = dissolved * drains * geo.area[i];
            let sprayed = (sprayed * geo.area[i]).min(load);
            from_spray += sprayed * dt;
            self.rock -= (load - sprayed) * dt;
            let mut leaving = arriving[i] + load;

            if let Some(cells) = land.lake_cells(i) {
                if cells[0] != c {
                    // Gathered at the outlet, whose turn comes last.
                    arriving[cells[0] as usize] += leaving;
                    continue;
                }
                leaving = self.salt_lake(geo, land, cells, leaving, dt);
            } else if self.lake[i] > 0.0 {
                // The lake is gone: rivers wash its salt away.
                leaving += std::mem::take(&mut self.lake[i]) / dt;
            }
            let flow = land.annual_discharge(i) * 1_000.0;
            self.river[i] = salinity(leaving, flow);
            match drainage.receiver[i] {
                Some(r) if terrain.is_ocean(r) => {
                    reaches_sea[self.sea_of[r as usize] as usize] += leaving * dt;
                }
                Some(r) => arriving[r as usize] += leaving,
                // The lowest point of a world without a sea.
                None => self.lake[i] += leaving * dt,
            }
        }
        for (sea, salt) in self.seas.iter_mut().zip(reaches_sea) {
            sea.salt += salt;
        }
        if let Some(m) = main {
            self.seas[m].salt -= from_spray;
            self.join_seas(geo, m, ground.gravity, dt);
        }
        for sea in &mut self.seas {
            let taken = sea.salt * -(-ground.activity * dt / (SEA_FLOOR_TAKES * YEAR)).exp_m1();
            // Brine beyond saturation lays down beds of rock salt.
            let most = SATURATED * sea.water;
            let left = (sea.salt - taken).min(most);
            self.rock += sea.salt - left;
            sea.salt = left;
        }
    }

    /// Adds `arriving` kg/s of salt to a lake for `dt` seconds. Returns what
    /// leaves through its outlet, kg/s.
    fn salt_lake(
        &mut self,
        geo: &Geometry,
        land: &LandWater,
        cells: &[u32],
        arriving: f64,
        dt: f64,
    ) -> f64 {
        let at = |c: &u32| *c as usize;
        let had: f64 = cells.iter().map(|c| self.lake[at(c)]).sum();
        let water: f64 = cells.iter().map(|c| land.lake[at(c)].max(0.0)).sum();
        let open: f64 = cells
            .iter()
            .map(|c| land.lake_share[at(c)] * geo.area[at(c)])
            .sum();
        // Water leaving by the outlet and buried as brine, kg s⁻¹.
        let out = land.annual_discharge(at(&cells[0])) * 1_000.0;
        let buried = BURIED_BRINE / YEAR * open;
        let came = arriving * dt;
        let (mut has, mut lost) = (had + came, 0.0);
        if water > 0.0 && out + buried > 0.0 {
            let rate = (out + buried) / water; // s⁻¹
            let holds = water * SATURATED / (1.0 - SATURATED);
            // Where the lake heads: what comes in balances what leaves.
            let heads = arriving / rate;
            let mixes = heads + (had - heads) * (-rate * dt).exp();
            has = if had.max(mixes) <= holds {
                mixes
            } else {
                // Brine leaves saturated, and what is left over is crust.
                (had + came - rate * holds * dt).max(mixes.min(holds))
            };
            // Guard: rounding must not make salt.
            has = has.clamp(0.0, had + came);
            lost = had + came - has;
        }
        let leaves = lost * out / (out + buried).max(1e-30);
        self.rock += lost - leaves;
        let salty = salinity(has, water);
        for c in cells {
            let i = at(c);
            let share = if water > 0.0 {
                land.lake[i].max(0.0) / water
            } else {
                1.0 / cells.len() as f64
            };
            self.lake[i] = has * share;
            self.lake_salinity[i] = salty;
        }
        leaves / dt
    }

    /// Lets the smaller seas trade water with the `main` one through straits.
    /// Fresh water that a sea gains or lacks flows out or in, and the denser of
    /// the two waters slides under the other (Bryden & Kinder 1991).
    fn join_seas(&mut self, geo: &Geometry, main: usize, gravity: f64, dt: f64) {
        if self.seas.len() < 2 {
            return;
        }
        let mut gains = vec![0.0; self.seas.len()];
        for i in 0..self.sea_of.len() {
            if let Some(g) = gains.get_mut(self.sea_of[i] as usize) {
                *g += self.gain[i] * geo.area[i];
            }
        }
        let outside = self.seas[main].salinity();
        for s in 0..self.seas.len() {
            if s == main {
                continue;
            }
            let sea = self.seas[s];
            let denser = HALINE_CONTRACTION * (sea.salinity() - outside).abs();
            let slides = 0.2
                * STRAIT_WIDTH
                * STRAIT_DEPTH
                * (gravity * denser * STRAIT_DEPTH).sqrt()
                * SEA_WATER_DENSITY;
            let rate = (gains[s].max(0.0) + slides) / sea.water;
            let enters = ((-gains[s]).max(0.0) + slides) * outside;
            let after = if rate * dt > 1e-9 {
                let heads = enters / rate;
                heads + (sea.salt - heads) * (-rate * dt).exp()
            } else {
                sea.salt + enters * dt
            };
            // Guard: a small sea can't take more than half the main one's salt.
            let change = (after - sea.salt).min(0.5 * self.seas[main].salt);
            self.seas[s].salt += change;
            self.seas[main].salt -= change;
        }
    }

    /// Takes over the sea's surface and the yearly means of a coarser map.
    /// `owner` gives the coarse cell of each cell, if it was sea (or land) there
    /// too.
    pub fn copy_from(&mut self, coarse: &Salt, owner: impl Fn(usize) -> Option<usize>) {
        for i in 0..self.lake.len() {
            let Some(k) = owner(i) else { continue };
            self.gain[i] = coarse.gain[k];
            if self.sea_of[i] != NONE {
                self.excess[i] = coarse.excess[k] * self.layer[i] / coarse.layer[k];
            }
        }
    }

    /// Takes over the seas of an earlier state of the same map.
    pub fn keep_seas(&mut self, earlier: &Salt) {
        for (sea, was) in self.seas.iter_mut().zip(&earlier.seas) {
            sea.salt = was.salt;
        }
    }

    /// Sets the salinity of every sea (the player's hand), kg/kg.
    pub fn set_sea_salinity(&mut self, salinity: f64) {
        for sea in &mut self.seas {
            sea.salt = salinity * sea.water;
        }
        // The surface keeps its pattern, scaled by nature from here on.
        self.excess.fill(0.0);
    }

    /// Fits the salt to a planet whose cells grew by the factor `growth`.
    pub(crate) fn resize(&mut self, growth: f64) {
        for sea in &mut self.seas {
            sea.salt *= growth;
            sea.water *= growth;
        }
        self.lake.iter_mut().for_each(|kg| *kg *= growth);
        self.rock *= growth;
    }

    /// Fits the salt to changed ground. Seas keep their salt as they split,
    /// merge, grow and shrink. `kept` is the sea water left in each hollow that
    /// was cut off, kg.
    pub(crate) fn terrain_changed(&mut self, geo: &Geometry, terrain: &Terrain, kept: &[f64]) {
        let n = self.lake.len();
        let old = std::mem::take(&mut self.seas);
        let old_of = self.sea_of.clone();
        let mut left: Vec<f64> = old.iter().map(|s| s.salt).collect();
        for i in 0..n {
            if kept[i] > 0.0 && old_of[i] != NONE {
                let s = old_of[i] as usize;
                let taken = (kept[i] * old[s].salinity()).min(left[s]);
                self.lake[i] += taken;
                left[s] -= taken;
            }
        }
        self.map_seas(geo, terrain);
        // Each old sea shares its salt among the seas that now cover its floor,
        // by the water they hold there.
        let depth = |i: usize| (terrain.sea_level() - terrain.elevation[i]).max(1.0) * geo.area[i];
        let mut covers = vec![0.0; old.len()];
        for i in 0..n {
            if old_of[i] != NONE && self.sea_of[i] != NONE {
                covers[old_of[i] as usize] += depth(i);
            }
        }
        for i in 0..n {
            let now = self.sea_of[i];
            if now == NONE {
                self.excess[i] = 0.0;
                self.gain[i] = 0.0;
                continue;
            }
            let sea = &mut self.seas[now as usize];
            sea.salt += std::mem::take(&mut self.lake[i]);
            self.lake_salinity[i] = 0.0;
            if old_of[i] != NONE {
                let s = old_of[i] as usize;
                sea.salt += left[s] * depth(i) / covers[s];
            }
        }
        for s in 0..old.len() {
            if covers[s] > 0.0 {
                continue;
            }
            // Nothing covers this floor any more. Its salt goes to the largest
            // sea, or lies where the last sea dried up.
            match self.main_sea() {
                Some(m) => self.seas[m].salt += left[s],
                None => {
                    let floor: Vec<usize> = (0..n).filter(|&i| old_of[i] as usize == s).collect();
                    for &i in &floor {
                        self.lake[i] += left[s] / floor.len() as f64;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirtbox_core::consts::EARTH_RADIUS;
    use dirtbox_grid::GeodesicGrid;

    const DAY: f64 = 86_400.0;

    /// Two seas of 4 km depth, one much smaller, on a planet of dry land.
    fn two_seas() -> (GeodesicGrid, Geometry, Terrain) {
        let grid = GeodesicGrid::new(16);
        let geo = Geometry::new(&grid, EARTH_RADIUS);
        let elevation = grid
            .cells()
            .map(|c| {
                let z = grid.position(c).z;
                if (0.2..=0.9).contains(&z) {
                    300.0
                } else {
                    -4_000.0
                }
            })
            .collect();
        let terrain = Terrain::from_elevation(&grid, elevation, 0.0);
        (grid, geo, terrain)
    }

    #[test]
    fn the_sea_is_salty_where_it_dries_and_fresh_where_it_rains() {
        let (grid, geo, terrain) = two_seas();
        let mut salt = Salt::new(&geo, &terrain, EARTH_SALINITY);
        assert_eq!(salt.seas.len(), 2);
        let before = salt.total();
        // A metre a year evaporates in the subtropics and rains out elsewhere.
        for d in 0..3_000 {
            for c in grid.cells() {
                let lat = grid.latitude(c).abs().to_degrees();
                let net = if (15.0..35.0).contains(&lat) {
                    -1.0
                } else {
                    0.356
                };
                salt.fresh[c as usize] = net * 1_000.0 / 365.0;
            }
            salt.stir(&geo, 5.0e4, DAY, (d as f64 + 1.0) * DAY);
        }
        let mean = |lo: f64, hi: f64| {
            let band: Vec<f64> = grid
                .cells()
                .filter(|&c| {
                    let lat = -grid.latitude(c).to_degrees();
                    (lo..hi).contains(&lat)
                })
                .map(|c| salt.sea_surface(c as usize) * 1e3)
                .collect();
            band.iter().sum::<f64>() / band.len() as f64
        };
        let (dry, wet) = (mean(18.0, 32.0), mean(45.0, 70.0));
        assert!((35.3..37.0).contains(&dry), "{dry}");
        assert!((33.5..34.9).contains(&wet), "{wet}");
        assert_eq!(salt.total(), before);
    }

    #[test]
    fn a_sea_that_dries_up_leaves_its_salt() {
        let (grid, geo, terrain) = two_seas();
        let mut salt = Salt::new(&geo, &terrain, EARTH_SALINITY);
        let before = salt.total();
        let kept = vec![0.0; grid.cell_count()];
        // The small sea's floor rises: its salt joins the other sea.
        let mut lifted = terrain.elevation.clone();
        for c in grid.cells() {
            if grid.position(c).z > 0.9 {
                lifted[c as usize] = 200.0;
            }
        }
        let one = Terrain::from_elevation(&grid, lifted, 0.0);
        salt.terrain_changed(&geo, &one, &kept);
        assert_eq!(salt.seas.len(), 1);
        assert!(salt.seas[0].salinity() > EARTH_SALINITY);
        assert!((salt.total() / before - 1.0).abs() < 1e-12);
        // Half the water gone, the rest is about twice as salty.
        let shallow = Terrain::from_elevation(&grid, one.elevation.clone(), -2_000.0);
        let was = salt.seas[0].salinity();
        salt.terrain_changed(&geo, &shallow, &kept);
        assert!((salt.seas[0].salinity() / was - 2.0).abs() < 0.01);
        // And when no sea is left, a crust lies on its floor.
        let dry = Terrain::from_elevation(&grid, one.elevation.clone(), -9_000.0);
        salt.terrain_changed(&geo, &dry, &kept);
        assert!(salt.seas.is_empty());
        let crust: f64 = salt.lake.iter().sum();
        assert!((crust / before - 1.0).abs() < 1e-12);
    }

    #[test]
    fn brine_dries_slowly_and_freezes_late() {
        assert!((brine_evaporates(0.0, 0.5) - 1.0).abs() < 1e-12);
        // The Dead Sea loses about a third less than a fresh lake would.
        let dead_sea = brine_evaporates(SATURATED, 0.4);
        assert!((0.5..0.7).contains(&dead_sea), "{dead_sea}");
        assert_eq!(sea_evaporates(EARTH_SALINITY, 0.8), 1.0);
        assert!((freezing(EARTH_SALINITY) - 271.35).abs() < 0.01);
    }
}
