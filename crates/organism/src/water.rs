//! How plants get water, hold on to it and spend it (design §4.10, stage W3).
//!
//! Water climbs a plant because its leaves pull on it. The pull has to beat
//! dry soil, salt in the water, the weight of the water column and its friction
//! on the way up. All four add up to one tension, and every plant has one it
//! can't exceed: near it the leaves close their pores, and past it the columns
//! of water break. Drought, salt and height are one problem for a plant, and
//! the same tough vessels answer all three.
//!
//! Open pores let CO₂ in and water out. How much carbon a kilogram of water
//! buys depends on the air, and on how the plant takes its CO₂ in: the common
//! way (C3), by concentrating it (C4), or at night (CAM).

use dirtbox_climate::physics::{leaf_dryness, saturation_vapour_pressure};

use crate::plant::PlantGenome;

/// Tension at which the leaves of the most tender plants have closed, MPa, and
/// how many times more the toughest can bear (Bartlett et al. 2012).
const TENDER: f64 = 1.5;
const TOUGHEST: f64 = 6.0;
/// Stored water that halves that, kg per m² of leaf. It is kept in big cells
/// with thin walls, which give up their water to a slight pull: cacti hardly
/// pull harder than 1 MPa, so they drink after rain and live on their store
/// until the next (Nobel 1988).
const SOFT: f64 = 2.0;
/// Salt that plants must be used to for it to double what their flesh bears,
/// g/kg: saltworts swell theirs with the salt that they take in.
const SALT_SWELLS: f64 = 20.0;
/// Pull of soil that is as wet as it can hold, and of soil that has given up
/// all that ordinary roots can take, MPa.
const MOIST_SOIL: f64 = 0.03;
const DRIEST_SOIL: f64 = 1.5;
/// Pull of salt water, MPa per g/kg: 2.5 MPa for the sea.
const SALT_PULLS: f64 = 0.07;
/// Pull that each metre of height adds, MPa: the weight of the water on Earth,
/// and its friction when open water would lose `BRISK` (kg m⁻² s⁻¹, 5 mm a
/// day) to the air (Koch et al. 2004).
const WATER_WEIGHS: f64 = 0.0098;
const FRICTION: f64 = 0.01;
const BRISK: f64 = 5.8e-5;

/// CO₂ inside leaves relative to the air outside: C3, C4 and CAM.
const INSIDE: [f64; 3] = [0.7, 0.4, 0.5];
/// Dryness of the air by night and by day, relative to the mean of both, for
/// leaves that open their pores then (Nobel 1991).
const NIGHT_DRYNESS: f64 = 0.35;
const DAY_DRYNESS: f64 = 2.0 - NIGHT_DRYNESS;
/// How much warmer than leaves that breathe freely leaves get when they shut
/// their pores in the sun, K (Jackson et al. 1981).
const SHUT_LEAVES_WARM: f64 = 5.0;
/// CO₂ at which C3 leaves gain nothing at 25 °C in today's oxygen, as a share
/// of the air, and the energy that makes it rise with heat, J/mol (Bernacchi
/// et al. 2001).
const COMPENSATION: f64 = 42.75e-6;
const COMPENSATION_ENERGY: f64 = 37_830.0;
/// CO₂ at which the enzyme of C3 leaves works at half speed in air without
/// oxygen, and the oxygen that doubles that, as shares of the air (Bernacchi et
/// al. 2001).
const ENZYME_HALF: f64 = 405e-6;
const OXYGEN_HINDERS: f64 = 0.278;
/// Yield of light in C4 leaves, relative to C3 leaves free of waste (Ehleringer
/// et al. 1997), and the CO₂ at which it halves.
const C4_YIELD: f64 = 0.66;
const C4_HALF: f64 = 15e-6;
/// The same for CAM leaves, which also pay to store acid overnight.
const CAM_YIELD: f64 = 0.55;
/// CO₂ that a kilogram of leaf water can hold as acid overnight, mol, and the
/// most that a m² of leaf takes in per night (Nobel 1991).
const ACID_ROOM: f64 = 0.1;
const ACID_MOST: f64 = 0.25;

/// Water in ordinary leaves, kg per m² of leaf.
const LEAF_WATER: f64 = 0.15;
/// What closed leaves still lose, relative to open water: the most wasteful,
/// and how much less the thriftiest lose (Duursma et al. 2019).
const LEAKS: f64 = 0.02;
const THRIFT: f64 = 0.1;
/// Carbon in the tissue that holds a kilogram of stored water, mol: a tenth of
/// a cactus is dry matter (Nobel 1991).
pub const FLESH: f64 = 3.3;

/// The air that leaves breathe.
#[derive(Clone, Copy, Debug)]
pub struct Air {
    /// Shares of the air's molecules.
    pub co2: f64,
    pub o2: f64,
    /// Surface pressure, Pa.
    pub pressure: f64,
}

/// Tension at which a plant's leaves have closed for good, MPa.
pub fn breaking_tension(g: &PlantGenome) -> f64 {
    let soft = SOFT * (1.0 + g.salt_tolerance as f64 / SALT_SWELLS);
    TENDER * TOUGHEST.powf(g.drought_tolerance as f64) / (1.0 + g.succulence as f64 / soft)
}

/// Pull of soil that is `wet` (0–1) of what it can hold, MPa.
pub fn soil_pull(wet: f64) -> f64 {
    MOIST_SOIL * (DRIEST_SOIL / MOIST_SOIL).powf(1.0 - wet.clamp(0.0, 1.0))
}

/// Pull of water with `salinity` g/kg of salt, MPa.
pub fn salt_pull(salinity: f64) -> f64 {
    SALT_PULLS * salinity
}

/// Pull needed to lift water to `height` m on a world with `gravity` times
/// Earth's, where open water loses `thirst` kg m⁻² s⁻¹ to the air, MPa.
pub fn height_pull(height: f64, gravity: f64, thirst: f64) -> f64 {
    height * (WATER_WEIGHS * gravity + FRICTION * (thirst / BRISK).min(3.0))
}

/// How far leaves open their pores against `pull` MPa, 0–1.
pub fn opening(g: &PlantGenome, pull: f64) -> f64 {
    (1.0 - pull / breaking_tension(g)).max(0.0)
}

/// CO₂ inside C3 leaves at which they gain nothing, as a share of the air.
fn compensation(air: &Air, temperature: f64) -> f64 {
    let heat = COMPENSATION_ENERGY / 8.314 * (1.0 / 298.15 - 1.0 / temperature.max(200.0));
    COMPENSATION * heat.exp() * air.o2 / 0.21
}

/// Yield of light in C3 leaves relative to leaves free of waste. In heat and
/// at low CO₂, their enzyme takes up more oxygen by mistake.
pub fn c3_yield(air: &Air, temperature: f64) -> f64 {
    let wasted = compensation(air, temperature);
    let inside = INSIDE[0] * air.co2;
    ((inside - wasted) / (inside + 2.0 * wasted)).max(0.0)
}

/// What a plant's way of photosynthesis earns and costs in some weather.
#[derive(Clone, Copy, Debug, Default)]
pub struct Photosynthesis {
    /// Yield of light by day and, through acid stored at night, by CAM,
    /// relative to leaves free of waste.
    pub day: f64,
    pub night: f64,
    /// Water that a mol of carbon costs by day and at night, kg.
    pub day_water: f64,
    pub night_water: f64,
    /// Shares of the carbon that come in the C3, C4 and CAM ways, and how each
    /// takes to closing pores.
    ways: [(f64, Closing); 3],
}

/// How leaves take to pores that are partly closed. CO₂ inside them falls until
/// it flows in as fast as it is used, so they save more water than carbon. But
/// they also heat up without the water that cools them, and lose more of it
/// through what stays open.
#[derive(Clone, Copy, Debug, Default)]
struct Closing {
    /// CO₂ inside the leaf when its pores are as open as it likes, CO₂ at which
    /// it gains nothing, and CO₂ that halves its speed, relative to the air's.
    inside: f64,
    wasted: f64,
    half: f64,
    /// How much drier the air seems to leaves that have shut their pores,
    /// relative to how it seems to leaves that breathe freely.
    warmed: f64,
}

impl Closing {
    /// Share of its carbon that a leaf still fixes when it loses only the
    /// share `water` of the water it would.
    fn keeps(&self, water: f64) -> f64 {
        let Self {
            inside,
            wasted,
            half,
            warmed,
        } = *self;
        if water >= 1.0 || inside <= wasted {
            return water.min(1.0);
        }
        if water <= 0.0 {
            return 0.0;
        }
        // How far pores open that lose this much, open·(1 + warmed·(1 − open)).
        let b = 1.0 + warmed;
        let open = 2.0 * water / (b + (b * b - 4.0 * warmed * water).max(0.0).sqrt());
        // The speed (c − wasted)/(c + half) has to match what flows in,
        // (1 − c)·open/(1 − inside): the smaller root for the carbon kept.
        let speed = (inside - wasted) / (inside + half);
        let slope = (1.0 - inside) / open;
        let b = speed * (1.0 + half) + slope;
        let c = 1.0 - wasted;
        2.0 * c / (b + (b * b - 4.0 * speed * slope * c).max(0.0).sqrt())
    }
}

impl Photosynthesis {
    pub fn of(g: &PlantGenome, air: &Air, temperature: f64, humidity: f64) -> Self {
        let [c3, c4, cam] = g.pathways();
        let dryness = leaf_dryness(temperature, humidity, air.pressure);
        // CO₂ diffuses in as water diffuses out: E/A = 1.6·D / (cₐ(1 − cᵢ/cₐ)).
        let water = |inside: f64, dryness: f64| {
            0.018 * 1.6 * dryness / (air.co2 * (1.0 - inside)).max(1e-12)
        };
        let c3 = c3 * c3_yield(air, temperature);
        let c4 = c4 * C4_YIELD * air.co2 / (air.co2 + C4_HALF);
        let day = c3 + c4;
        let night = cam * CAM_YIELD * air.co2 / (air.co2 + C4_HALF);
        let all = (day + night).max(1e-12);
        let of_air = |x: f64| x / air.co2.max(1e-9);
        let vapour = |t: f64| saturation_vapour_pressure(t) / air.pressure.max(1.0);
        let by_day = (vapour(temperature + SHUT_LEAVES_WARM) - vapour(temperature))
            / (DAY_DRYNESS * dryness);
        let concentrating = |inside: f64, warmed: f64| Closing {
            inside,
            wasted: 0.0,
            half: of_air(C4_HALF),
            warmed,
        };
        let common = Closing {
            inside: INSIDE[0],
            wasted: of_air(compensation(air, temperature)),
            half: of_air(ENZYME_HALF * (1.0 + air.o2 / OXYGEN_HINDERS)),
            warmed: by_day,
        };
        Self {
            day,
            night,
            ways: [
                (c3 / all, common),
                (c4 / all, concentrating(INSIDE[1], by_day)),
                (night / all, concentrating(INSIDE[2], 0.0)),
            ],
            day_water: DAY_DRYNESS
                * (c3 * water(INSIDE[0], dryness) + c4 * water(INSIDE[1], dryness))
                / day.max(1e-12),
            night_water: water(INSIDE[2], NIGHT_DRYNESS * dryness),
        }
    }

    /// Share of its carbon that a plant still fixes when it gets only the share
    /// `water` of what wide open pores would use.
    pub fn keeps(&self, water: f64) -> f64 {
        self.ways
            .iter()
            .map(|(share, way)| share * way.keeps(water))
            .sum()
    }
}

/// CO₂ that a m² of leaf can take in per night, mol.
pub fn night_room(g: &PlantGenome) -> f64 {
    (ACID_ROOM * held(g)).min(ACID_MOST) * g.pathways()[2]
}

/// Water in the leaves and fleshy parts, kg per m² of leaf.
pub fn held(g: &PlantGenome) -> f64 {
    LEAF_WATER + g.succulence as f64
}

/// What closed leaves still lose, relative to open water.
pub fn leaks(g: &PlantGenome) -> f64 {
    LEAKS * THRIFT.powf(g.drought_tolerance as f64)
}

/// Shares `supply` out among cohorts that want `wanted` of it, in proportion to
/// their `claims`; what one leaves over goes to the others. Returns the share
/// of its wish that each gets.
pub fn ration(wanted: &[f64], claims: &[f64], supply: f64) -> Vec<f64> {
    let mut granted = vec![1.0; wanted.len()];
    if wanted.iter().sum::<f64>() <= supply {
        return granted;
    }
    let mut left = supply.max(0.0);
    let mut open: Vec<usize> = (0..wanted.len()).filter(|&k| wanted[k] > 0.0).collect();
    loop {
        let claimed: f64 = open.iter().map(|&k| claims[k]).sum();
        let fair = |k: usize| {
            if claimed > 0.0 {
                left * claims[k] / claimed
            } else {
                0.0
            }
        };
        let (content, short): (Vec<usize>, Vec<usize>) =
            open.iter().partition(|&&k| wanted[k] <= fair(k));
        if content.is_empty() {
            for k in short {
                granted[k] = fair(k) / wanted[k];
            }
            return granted;
        }
        for k in content {
            left -= wanted[k];
        }
        open = short;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TODAY: Air = Air {
        co2: 280e-6,
        o2: 0.21,
        pressure: 1.013e5,
    };

    #[test]
    fn concentrating_co2_pays_in_heat_and_thin_air_only() {
        let c4 = |air: &Air| {
            // The temperature above which C4 leaves yield more.
            (270..320)
                .map(f64::from)
                .find(|&t| c3_yield(air, t) < C4_YIELD * air.co2 / (air.co2 + C4_HALF))
                .unwrap_or(f64::INFINITY)
        };
        let now = c4(&TODAY) - 273.15;
        // Pre-industrial air: about 15–20 °C (Ehleringer et al. 1997).
        assert!((12.0..22.0).contains(&now), "{now}");
        let rich = Air {
            co2: 1000e-6,
            ..TODAY
        };
        assert!(c4(&rich) - 273.15 > 38.0);
    }

    #[test]
    fn scarce_water_goes_by_claims_and_nothing_is_left_over() {
        let wanted = [1.0, 5.0, 5.0];
        let got: Vec<f64> = ration(&wanted, &[1.0, 1.0, 3.0], 6.0)
            .iter()
            .zip(wanted)
            .map(|(share, w)| share * w)
            .collect();
        assert!((got.iter().sum::<f64>() - 6.0).abs() < 1e-12);
        assert_eq!(got[0], 1.0);
        assert!((got[2] / got[1] - 3.0).abs() < 1e-9);
        assert_eq!(ration(&wanted, &[1.0; 3], 12.0), vec![1.0; 3]);
    }

    #[test]
    fn c4_and_cam_save_water() {
        let of = |g: &PlantGenome| Photosynthesis::of(g, &TODAY, 303.0, 0.4);
        let (c3, c4) = (of(&PlantGenome::grass()), of(&PlantGenome::savanna_grass()));
        let cam = of(&PlantGenome::cactus());
        assert!((1.8..2.2).contains(&(c3.day_water / c4.day_water)));
        // Four to ten times the carbon for the water (Ting 1985).
        assert!((4.0..10.0).contains(&(c3.day_water / cam.night_water)));
        assert_eq!((c3.night, cam.day), (0.0, 0.0));
    }

    #[test]
    fn half_closed_pores_save_more_water_than_they_cost_carbon() {
        for (plant, carbon) in [
            (PlantGenome::grass(), 0.55..0.75),
            (PlantGenome::savanna_grass(), 0.55..0.75),
            (PlantGenome::cactus(), 0.8..0.9),
        ] {
            let way = Photosynthesis::of(&plant, &TODAY, 298.0, 0.6);
            let half = way.keeps(0.5);
            assert!(carbon.contains(&half), "{half}");
            assert!((way.keeps(1.0) - 1.0).abs() < 1e-9 && way.keeps(0.0) == 0.0);
            let mut last = 0.0;
            for k in 1..=20 {
                let kept = way.keeps(k as f64 / 20.0);
                assert!(kept > last && kept >= k as f64 / 20.0 - 1e-9);
                last = kept;
            }
        }
    }

    #[test]
    fn no_tree_stands_much_above_a_hundred_metres() {
        // Where the leaves of a tree with fairly tough vessels have closed, m.
        let limit = |gravity: f64, wet: f64| {
            let mut tree = PlantGenome::tree();
            tree.drought_tolerance = 0.3;
            (1..1000)
                .map(f64::from)
                .find(|&h| opening(&tree, soil_pull(wet) + height_pull(h, gravity, 3e-5)) <= 0.0)
                .unwrap()
        };
        let earth = limit(1.0, 1.0);
        assert!((110.0..220.0).contains(&earth), "{earth} m");
        assert!(limit(2.0, 1.0) < 0.7 * earth, "heavy worlds");
        assert!(limit(1.0, 0.2) < 0.85 * earth, "dry ground");
    }

    #[test]
    fn sea_water_is_out_of_reach_of_tender_plants() {
        assert_eq!(opening(&PlantGenome::grass(), salt_pull(100.0)), 0.0);
        assert!(opening(&PlantGenome::saltwort(), salt_pull(60.0)) > 0.3);
    }
}
