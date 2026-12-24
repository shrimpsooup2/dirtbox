//! What goes on inside lakes (design §4.10): ice on top, and layers of water
//! that part when the surface warms and mix again when it cools.
//!
//! - **Water is densest a few degrees above freezing**, 4 °C when fresh. A lake
//!   colder or warmer than that at the top keeps its surface water there.
//! - **Lakes warm and cool slowly.** Air and sun change the surface layer by a
//!   few tens of watts per m² and degree (Edinger et al. 1968), so the deeper it
//!   is, the longer it takes.
//! - **Mixing costs energy** (Kraus & Turner 1967). New warmth floats, and
//!   carrying it down lifts the heavier water below. The wind supplies the
//!   energy, and so does water that cools and sinks, but turbulence dies away
//!   on its way down. A warming lake therefore parts into layers, and a cooling
//!   one is stirred deeper and deeper.
//! - **On small lakes the wind has little room to push**, so the depth it can
//!   stir to also grows with the lake's width (Gorham & Boyce 1989).
//! - **When the surface gets denser than the depths, the lake turns over.**
//!   Lakes with cold winters do so in spring and autumn; lakes that are always
//!   warm do so briefly in the coolest season, if at all.
//! - **Ice** forms once the surface has cooled to freezing, thickens and melts
//!   by Stefan's law, and shuts the wind out.
//!
//! Rivers warm, cool and freeze by the same rules, but their current keeps them
//! stirred.
//!
//! The heat of lakes is only followed, not fed back to the climate, whose
//! cells already count their surface layer.

use dirtbox_core::consts::{FREEZING_FRESH, FRESH_WATER_DENSITY, ICE_DENSITY, LATENT_FUSION};

/// Shallowest surface layer, m.
const LEAST_LAYER: f64 = 1.0;
/// Heat that a lake's surface trades with the weather, by sunlight, warmth,
/// evaporation and radiation together, W m⁻² K⁻¹ (Edinger et al. 1968).
const HEAT_TRADE: f64 = 25.0;
/// Heat capacity of water, J m⁻³ K⁻¹.
const HEAT_CAPACITY: f64 = 4.19e6;
/// Share of the wind's stirring, ρ u*³, and of the energy that sinking cold
/// water sets free, that goes into mixing (Niiler & Kraus 1977).
const WIND_MIXES: f64 = 1.25;
const SINKING_MIXES: f64 = 0.2;
/// Turbulence that dies away in the stirred layer, W per kg (Kim 1976).
const DIES_AWAY: f64 = 2.0e-8;
/// Turbulence that waves inside a lake keep up where its layers meet, W per
/// kg: open lakes have about 10⁻⁹ to 10⁻⁸ (Wüest & Lorke 2003).
const INNER_WAVES: f64 = 5.0e-9;
/// Heat that still water conducts, m² s⁻¹, and thickness of the boundary that
/// it has to cross, m.
const CONDUCTS: f64 = 1.4e-7;
const BOUNDARY: f64 = 5.0;
/// Longest step of the mixing, s.
const LONGEST_STEP: f64 = 86_400.0;
/// Ice this thick covers the whole lake, m.
const COVERS: f64 = 0.05;
/// Heat conductivity of lake ice, W m⁻¹ K⁻¹.
const ICE_CONDUCTS: f64 = 2.0;
/// Heat that air brings to melting ice, W m⁻² K⁻¹.
const MELTING: f64 = 15.0;

/// Density of lake water at `celsius` °C with `salinity` kg/kg of salt, kg m⁻³
/// (Heggen 1983 for fresh water). Salt lowers the temperature at which water
/// is densest.
pub fn density(celsius: f64, salinity: f64) -> f64 {
    let densest = 3.98 - 215.0 * salinity;
    1000.0 * (1.0 - 1.9549e-5 * (celsius - densest).abs().powf(1.68)) + 780.0 * salinity
}

/// What a lake feels from outside.
pub struct Weather {
    /// Mean depth of the lake, m.
    pub depth: f64,
    /// How far the wind blows over it, m.
    pub fetch: f64,
    /// Air temperature over the lake, K.
    pub temperature: f64,
    /// Drag of the wind on the water, N m⁻².
    pub stress: f64,
    /// Salt in the water, kg/kg, and its freezing point, K.
    pub salinity: f64,
    pub freezing: f64,
    pub gravity: f64,
    /// The coldest month's mean, for the depths of lakes met for the first
    /// time, K.
    pub coldest: f64,
}

/// The layers of the lakes in every cell.
pub struct Lakes {
    /// Ice on the lakes, m.
    pub ice: Vec<f64>,
    /// Depth of the surface layer, m: the whole lake when it is mixed, 0
    /// without a lake.
    pub top: Vec<f64>,
    /// Temperature of the water below, K.
    pub deep: Vec<f64>,
    /// Water that trades places between the layers, m s⁻¹.
    pub mixing: Vec<f64>,
    /// Temperature of the surface layer, K.
    pub surface: Vec<f64>,
    /// Temperature of the river that leaves each cell, K (0 without one), and
    /// the ice on it, m.
    pub river: Vec<f64>,
    pub river_ice: Vec<f64>,
}

/// Ice of `ice` m after `dt` seconds in air `below` K colder than freezing
/// (Stefan's law).
fn thickens(ice: f64, below: f64, dt: f64) -> f64 {
    let frost = ICE_DENSITY * LATENT_FUSION;
    if below > 0.0 {
        (ice * ice + 2.0 * ICE_CONDUCTS * below * dt / frost).sqrt()
    } else {
        (ice + MELTING * below * dt / frost).max(0.0)
    }
}

impl Lakes {
    pub fn new(cells: usize) -> Self {
        Self {
            ice: vec![0.0; cells],
            top: vec![0.0; cells],
            deep: vec![0.0; cells],
            mixing: vec![0.0; cells],
            surface: vec![0.0; cells],
            river: vec![0.0; cells],
            river_ice: vec![0.0; cells],
        }
    }

    /// Share of a lake's water that lies below the surface layer, 0–1, for a
    /// lake `depth` m deep.
    pub fn deep_share(&self, i: usize, depth: f64) -> f64 {
        if depth > 0.0 {
            (1.0 - self.top[i] / depth).max(0.0)
        } else {
            0.0
        }
    }

    /// No lake here.
    pub fn clear(&mut self, i: usize) {
        self.ice[i] = 0.0;
        self.top[i] = 0.0;
        self.deep[i] = 0.0;
        self.mixing[i] = 0.0;
        self.surface[i] = 0.0;
    }

    /// Warms, cools and freezes the river that leaves cell `i`, `depth` m deep,
    /// for `dt` seconds in air of `air` K.
    pub fn flow(&mut self, i: usize, depth: f64, air: f64, freezing: f64, dt: f64) {
        if depth <= 0.0 {
            (self.river[i], self.river_ice[i]) = (0.0, 0.0);
            return;
        }
        let iced = self.river_ice[i] > COVERS;
        if self.river_ice[i] > 0.0 {
            self.river_ice[i] = thickens(self.river_ice[i], freezing - air, dt).min(depth);
        }
        let old = if self.river[i] > 0.0 {
            self.river[i]
        } else {
            air.max(freezing)
        };
        let to = if iced { freezing } else { air };
        let holds = HEAT_CAPACITY * depth;
        let mut now = old + (to - old) * (1.0 - (-HEAT_TRADE * dt / holds).exp());
        if now < freezing {
            self.river_ice[i] += holds * (freezing - now) / (ICE_DENSITY * LATENT_FUSION);
            now = freezing;
        }
        self.river[i] = now;
    }

    /// Advances the lakes of cell `i` by `dt` seconds.
    pub fn step(&mut self, i: usize, w: &Weather, dt: f64) {
        if w.depth <= 0.0 {
            self.clear(i);
            return;
        }
        if self.top[i] <= 0.0 {
            // A lake met for the first time: its depths keep the cold of
            // winter, but water settles no colder than where it is densest.
            let surface = w.temperature.max(w.freezing);
            let densest = FREEZING_FRESH + 3.98 - 215.0 * w.salinity;
            self.deep[i] = w.coldest.max(densest).max(w.freezing).min(surface);
            self.top[i] = w.depth.min(LEAST_LAYER);
            self.surface[i] = surface;
        }
        // Water comes and goes in the surface layer.
        self.top[i] = self.top[i].min(w.depth);
        let parts = (dt / LONGEST_STEP).ceil();
        for _ in 0..parts as usize {
            self.stir(i, w, dt / parts);
        }
    }

    /// One short step of [`Self::step`].
    fn stir(&mut self, i: usize, w: &Weather, dt: f64) {
        let heavy = |t: f64| density(t - FREEZING_FRESH, w.salinity);
        let (g, depth) = (w.gravity, w.depth);
        let mut top = self.top[i];
        let old = self.surface[i];

        // --- Ice, and warming or cooling ---
        let frost = ICE_DENSITY * LATENT_FUSION;
        let iced = self.ice[i] > COVERS;
        if self.ice[i] > 0.0 {
            self.ice[i] = thickens(self.ice[i], w.freezing - w.temperature, dt).min(depth);
        }
        // Temperature of a surface layer `deep` m thick after this step.
        let warmed = |deep: f64| {
            let to = if iced { w.freezing } else { w.temperature };
            old + (to - old) * (1.0 - (-HEAT_TRADE * dt / (HEAT_CAPACITY * deep)).exp())
        };

        // --- What the wind and the weather do to the surface layer ---
        let wind = if iced {
            0.0
        } else {
            WIND_MIXES * FRESH_WATER_DENSITY * (w.stress / FRESH_WATER_DENSITY).powf(1.5) * dt
        };
        let mut surface = warmed(top);
        // Energy that carrying the new lightness down through the layer takes,
        // or, if negative, that new weight sets free by sinking, and what dies
        // away in the layer, J m⁻².
        let takes = 0.5 * g * (heavy(old) - heavy(surface)) * top * top;
        let lost = FRESH_WATER_DENSITY * DIES_AWAY * top * dt;
        let energy = if takes > 0.0 {
            wind - takes - lost
        } else {
            (wind - SINKING_MIXES * takes - lost).max(0.0)
        };
        if energy < 0.0 {
            // The warmth stays in as thick a layer as the wind can stir. The
            // water left behind joins the depths.
            let thinner = (wind / (takes + lost) * top).max(LEAST_LAYER).min(top);
            let (left, there) = (top - thinner, depth - top);
            if left > 0.0 {
                self.deep[i] = (self.deep[i] * there + old * left) / (left + there);
            }
            top = thinner;
            surface = warmed(top);
        }
        if surface < w.freezing {
            self.ice[i] += HEAT_CAPACITY * top * (w.freezing - surface) / frost;
            surface = w.freezing;
        }

        // --- Stirring in water from below ---
        if top < depth {
            let resists = heavy(self.deep[i]) - heavy(surface);
            let reach = if resists <= 0.0 {
                depth
            } else {
                let room = 2.0 * (w.stress / (g * resists) * w.fetch).sqrt();
                let deeper = top + 2.0 * energy.max(0.0) / (g * resists * top);
                deeper.min(room.max(top)).min(depth)
            };
            surface = (surface * top + self.deep[i] * (reach - top)) / reach;
            top = reach;
        }
        self.top[i] = top;
        self.surface[i] = surface;

        // --- What still mixes across the boundary ---
        let below = depth - top;
        if below <= 0.0 {
            self.deep[i] = surface;
            self.mixing[i] = 0.0;
            return;
        }
        // Waves inside the lake keep up a little turbulence, and a fifth of its
        // energy can lift heavy water across the boundary (Osborn 1980), the
        // more the smaller the step in density. Still water only conducts.
        let step = g * (heavy(self.deep[i]) - heavy(surface)) / FRESH_WATER_DENSITY;
        let turbulence = if iced { 0.0 } else { INNER_WAVES };
        // Guard: layers of nearly the same density trade no faster than this.
        self.mixing[i] = (0.2 * turbulence / step.max(1.0e-6)).max(CONDUCTS / BOUNDARY);
        // Both layers move towards the same mean.
        let gap = self.deep[i] - surface;
        let evens = 1.0 / top + 1.0 / below;
        let traded = gap / evens * (1.0 - (-self.mixing[i] * dt * evens).exp());
        self.surface[i] += traded / top;
        self.deep[i] -= traded / below;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DAY: f64 = 86_400.0;

    /// What the tenth year of a lake is like.
    #[derive(Debug)]
    struct Year {
        /// Times it turned over: whole after at least ten parted days.
        overturns: usize,
        /// Days it was parted, and the shallowest surface layer, m.
        parted: usize,
        shallowest: f64,
        /// Thickest ice, m.
        ice: f64,
        /// Surface and depths at the height of summer, °C.
        summer: (f64, f64),
    }

    /// Ten years of a lake `depth` m deep under seasons of ±`swing` K around
    /// `mean` °C.
    fn year(depth: f64, mean: f64, swing: f64) -> Year {
        let mut lakes = Lakes::new(1);
        let mut year = Year {
            overturns: 0,
            parted: 0,
            shallowest: depth,
            ice: 0.0,
            summer: (0.0, 0.0),
        };
        let mut apart = 0;
        for d in 0..3650 {
            let season = (d as f64 / 365.0 * std::f64::consts::TAU).sin();
            let weather = Weather {
                depth,
                fetch: 10e3,
                temperature: FREEZING_FRESH + mean + swing * season,
                stress: 0.05,
                salinity: 1e-4,
                freezing: FREEZING_FRESH,
                gravity: 9.81,
                coldest: FREEZING_FRESH + mean - swing,
            };
            lakes.step(0, &weather, DAY);
            let last = d >= 3285;
            if lakes.deep_share(0, depth) > 0.0 {
                apart += 1;
                year.parted += last as usize;
            } else {
                year.overturns += (last && apart >= 10) as usize;
                apart = 0;
            }
            if last {
                year.shallowest = year.shallowest.min(lakes.top[0]);
                year.ice = year.ice.max(lakes.ice[0]);
                if d % 365 == 110 {
                    let celsius = |t: f64| t - FREEZING_FRESH;
                    year.summer = (celsius(lakes.surface[0]), celsius(lakes.deep[0]));
                }
            }
        }
        year
    }

    #[test]
    fn big_rivers_freeze_after_weeks_of_frost() {
        let mut lakes = Lakes::new(1);
        let mut days = |air: f64, n: usize, depth: f64| {
            for _ in 0..n {
                lakes.flow(0, depth, FREEZING_FRESH + air, FREEZING_FRESH, DAY);
            }
            (lakes.river[0] - FREEZING_FRESH, lakes.river_ice[0])
        };
        // A cold night does nothing to a river 5 m deep that is still warm.
        assert_eq!(days(15.0, 60, 5.0).1, 0.0);
        let (t, ice) = days(-5.0, 1, 5.0);
        assert!(ice == 0.0 && (10.0..15.0).contains(&t), "{t} °C, {ice} m");
        // A Siberian winter covers it with up to two metres of ice (the Lena's
        // bears lorries), which is gone by June.
        let (t, ice) = days(-25.0, 150, 5.0);
        assert!(t == 0.0 && (1.0..2.2).contains(&ice), "{ice} m");
        assert_eq!(days(10.0, 60, 5.0).1, 0.0);
    }

    #[test]
    fn water_is_densest_near_four_degrees() {
        assert!(density(4.0, 0.0) > density(0.0, 0.0));
        assert!(density(4.0, 0.0) > density(8.0, 0.0));
        assert!((density(20.0, 0.0) - 998.2).abs() < 0.3);
        assert!((density(20.0, 0.035) - 1_025.0).abs() < 3.0);
    }

    #[test]
    fn temperate_lakes_turn_over_twice_a_year_and_warm_ones_once() {
        let temperate = year(40.0, 8.0, 14.0);
        eprintln!("temperate: {temperate:?}");
        assert_eq!(temperate.overturns, 2);
        assert!((0.1..1.0).contains(&temperate.ice), "{temperate:?}");
        let (surface, depths) = temperate.summer;
        assert!((14.0..22.0).contains(&surface) && (4.0..12.0).contains(&depths));
        // Warm lakes mix in the cool season only (Lewis 1996).
        let tropical = year(150.0, 26.0, 1.5);
        eprintln!("deep, tropical: {tropical:?}");
        assert_eq!(tropical.overturns, 1);
        assert!(tropical.parted > 200 && tropical.ice == 0.0);
        assert!((8.0..40.0).contains(&tropical.shallowest));
        // Wind stirs shallow lakes to the bed most of the time.
        let shallow = year(3.0, 12.0, 10.0);
        eprintln!("shallow: {shallow:?}");
        assert!(shallow.parted < 100 && shallow.overturns == 0);
    }

    #[test]
    fn a_lake_keeps_the_heat_that_it_mixes() {
        // With no trade with the air, stirring only moves heat about.
        let mut lakes = Lakes::new(1);
        let mut weather = Weather {
            depth: 100.0,
            fetch: 50e3,
            temperature: 295.0,
            stress: 0.0,
            salinity: 1e-4,
            freezing: FREEZING_FRESH,
            gravity: 9.81,
            coldest: 285.0,
        };
        lakes.step(0, &weather, 60.0 * DAY);
        weather.stress = 0.1;
        for _ in 0..200 {
            let heat = |l: &Lakes| l.surface[0] * l.top[0] + l.deep[0] * (100.0 - l.top[0]);
            let before = heat(&lakes);
            weather.temperature = lakes.surface[0];
            lakes.step(0, &weather, DAY);
            assert!((heat(&lakes) / before - 1.0).abs() < 1e-12);
        }
        assert!(lakes.top[0] > 5.0);
    }
}
