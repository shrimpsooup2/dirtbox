//! Water and air in animal bodies (design §4.10, stage W4): what a body loses
//! through its skin, breath, urine and dung, what flows in and out of it in the
//! sea, and how much oxygen it can take up. Everything follows from its parts,
//! its size and what surrounds it.

use dirtbox_climate::physics::{saturation_growth, saturation_vapour_pressure};

use super::body::Medium;
use super::genome::{AnimalGenome, PartKind};

/// Water in lean tissue, kg per kg.
pub const LEAN_WATER: f64 = 0.73;
/// Heat that evaporates water from a body, J kg⁻¹.
pub const LATENT_HEAT: f64 = 2.4e6;
/// Heat that turns a kg of snow at 0 °C into water, J, and that warms a kg of
/// water or snow by a kelvin.
pub const MELTS: f64 = 3.34e5;
pub const WATER_HEAT: f64 = 4186.0;
pub const SNOW_HEAT: f64 = 2100.0;
/// Heat that warms a kg of body by a kelvin, J.
pub const BODY_HEAT: f64 = 3500.0;

/// Water formed when a mol C of sugar, protein and fat is burned, kg: 0.56, 0.40
/// and 1.07 g per g.
pub const SUGAR_WATER: f64 = 0.015;
pub const PROTEIN_WATER: f64 = 0.009;
pub const FAT_WATER: f64 = 0.0167;

// --- Skin ---------------------------------------------------------------------
/// How still air slows vapour on its way off a body, s m⁻¹. Heat takes the same
/// way, so a wet body cools to the wet-bulb temperature.
const STILL_AIR: f64 = 110.0;
/// How bare, moist skin slows it, s m⁻¹, and how many times more wax, scales or
/// horn do at best: frogs lose water like a pond, desert lizards and beetles
/// 500 times more slowly (Lillywhite 2006).
const BARE_SKIN: f64 = 100.0;
const SEALED: f64 = 500.0;
/// Vapour spreading through still air in fur, m² s⁻¹.
const VAPOUR_SPREADS: f64 = 2.5e-5;
/// Share of a body that is shell when it can hide in it whole.
const FULL_SHELL: f64 = 0.1;
/// Skin still open to the air when a body has drawn back behind its shell, and
/// when it has sealed the door for a long wait (land snails and mussels).
const HIDDEN: f64 = 0.03;
const SHUT: f64 = 0.002;

// --- Breath -------------------------------------------------------------------
/// Oxygen in today's air, bar.
pub const OXYGEN_TODAY: f64 = 0.21;
/// Energy that a mol of oxygen sets free, J.
const JOULES_PER_OXYGEN: f64 = 450e3;
/// Most power that lungs of 1% of the body's mass support in today's air, W per
/// kg^¾ (mammals reach ten to twenty times their resting power).
const LUNGS: f64 = 55.0;
/// The same for gills in water in balance with today's air, which holds a
/// thirtieth of the oxygen: a trout of 1 kg with 3% of gills burns 2 W at most.
const GILLS: f64 = 0.65;
/// Gills collapse in air: what is left of them. A trout out of water takes up
/// next to nothing (Ferguson & Tufts 1992).
const COLLAPSED: f64 = 0.01;
/// Power that oxygen soaking through bare skin supports in today's air, W m⁻²:
/// it diffuses through 50 µm of tissue.
const SKIN_BREATHES: f64 = 1.35;
/// Share of the oxygen in a breath that lungs take out.
const TAKEN: f64 = 0.25;
/// How close to the temperature of the air a perfect nose cools the breath it
/// lets out.
const NOSE: f64 = 0.9;

// --- Salt and waste -----------------------------------------------------------
/// How many times saltier than the body the best kidneys make urine (desert
/// rodents), and the kidney's share of the body that this takes.
const LOOPS: f64 = 20.0;
const KIDNEYS: f64 = 0.004;
/// Salt that glands or gills of 1% of the body's mass shed, g s⁻¹ per kg^¾
/// (gulls and marine fish).
const PUMPS: f64 = 0.02;
/// Cost of moving a gram of salt against its gradient, J.
pub const PUMPING: f64 = 800.0;
/// Water that a salt gradient of 1 g/kg draws through bare skin and through
/// gills, kg m⁻² s⁻¹ (from the urine of frogs and trout in fresh water).
const SKIN_SOAKS: f64 = 8.0e-7;
const GILLS_SOAK: f64 = 2.0e-7;
/// Surface of gills of 1% of the body's mass, m² per kg^¾.
const GILL_SURFACE: f64 = 0.12;
/// Salt that pulls on water like a mol N of urea, g.
pub const UREA_PULLS: f64 = 17.5;
/// Water that carries a mol N away as ammonia (which is poisonous unless
/// diluted) and as a paste of uric acid, kg.
pub const AMMONIA_WATER: f64 = 7.0;
pub const URIC_WATER: f64 = 0.14;
/// What it costs to make ammonia, urea and uric acid, with the energy lost in
/// them, J per mol N.
pub const WASTE_COSTS: [f64; 3] = [0.0, 140e3, 300e3];
/// Water in dung, kg per kg of dry matter, from a gut of no length, and the
/// gut's share of the body that dries it e-fold (cattle pass 3, camels and
/// desert rodents under 1).
const WET_DUNG: f64 = 4.0;
const DRYING_GUT: f64 = 0.15;

/// What surrounds a body.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Around {
    pub medium: Medium,
    /// Temperature of the air or water, K.
    pub temperature: f64,
    /// Relative humidity of the air, 0–1.
    pub humidity: f64,
    /// Oxygen in the air, and in the water that it swims in, bar.
    pub air_oxygen: f64,
    pub water_oxygen: f64,
    /// Salt in the water that it swims in, g/kg.
    pub salinity: f64,
    /// Ice keeps it from coming up for air.
    pub iced: bool,
}

impl Around {
    /// Mild, fairly dry air on Earth at `temperature` K.
    pub fn air(temperature: f64, humidity: f64) -> Self {
        Around {
            medium: Medium::Land,
            temperature,
            humidity,
            air_oxygen: OXYGEN_TODAY,
            water_oxygen: 0.0,
            salinity: 0.0,
            iced: false,
        }
    }

    /// Water full of oxygen, with `salinity` g/kg of salt.
    pub fn water(temperature: f64, salinity: f64) -> Self {
        Around {
            medium: Medium::Water,
            temperature,
            humidity: 1.0,
            air_oxygen: OXYGEN_TODAY,
            water_oxygen: OXYGEN_TODAY,
            salinity,
            iced: false,
        }
    }

    /// Vapour in the air, kg m⁻³.
    pub fn vapour(&self) -> f64 {
        self.humidity * saturated_vapour(self.temperature)
    }
}

/// Vapour in saturated air at `t` K, kg m⁻³.
pub fn saturated_vapour(t: f64) -> f64 {
    saturation_vapour_pressure(t) * 0.018_015 / (8.314 * t.max(100.0))
}

/// How much a body shows of itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Posture {
    Awake,
    /// Shut down, waiting for better times.
    Dormant,
}

/// What a body's parts can do with water, salt and oxygen at its size.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Waterworks {
    /// Skin, m².
    pub surface: f64,
    /// How skin and fur slow vapour, s m⁻¹.
    pub skin: f64,
    pub fur: f64,
    /// How bare the skin is to oxygen, water and salt, 0–1.
    pub bare: f64,
    /// Skin open to the air while it is awake and while it is dormant, 0–1.
    pub open: f64,
    pub shut: f64,
    /// Power that oxygen through its skin, lungs and gills supports in
    /// today's air, W.
    pub skin_power: f64,
    pub lung_power: f64,
    pub gill_power: f64,
    /// Folds of the nose, 0–1.
    pub nose: f64,
    /// How many times saltier than its body fluids it can make its urine.
    pub loops: f64,
    /// Most salt that glands and gills shed, g s⁻¹.
    pub pumps: f64,
    /// Water that a salt gradient of 1 g/kg draws through the gills, kg s⁻¹.
    pub gill_soaks: f64,
    /// Water in its dung, kg per kg of dry matter.
    pub dung: f64,
}

impl Waterworks {
    /// `shares` are the parts' shares of lean tissue, `mass` the body's, kg,
    /// `surface` its skin, m², and `pelt` the depth of its fur, m.
    pub fn new(
        g: &AnimalGenome,
        shares: &[f64; PartKind::ALL.len()],
        mass: f64,
        surface: f64,
        pelt: f64,
    ) -> Self {
        let share = |k: PartKind| shares[k.index()];
        let sealing = g.param(PartKind::Integument, |p| p.b);
        let bare = SEALED.powf(-sealing);
        let shell = (share(PartKind::Armour) / FULL_SHELL).min(1.0);
        let active = g.activity as f64;
        let size = mass.powf(0.75) / 0.01;
        let (lung, gill, kidney) = (
            share(PartKind::Lung),
            share(PartKind::Gill),
            share(PartKind::Kidney),
        );
        let loops = g.param(PartKind::Kidney, |p| p.a) * (1.0 - (-kidney / KIDNEYS).exp());
        let glands =
            kidney * g.param(PartKind::Kidney, |p| p.b) + gill * g.param(PartKind::Gill, |p| p.b);
        Waterworks {
            surface,
            skin: BARE_SKIN / bare,
            fur: pelt / VAPOUR_SPREADS,
            bare,
            open: 1.0 - shell * (1.0 - HIDDEN) * (1.0 - active),
            shut: 1.0 - shell * (1.0 - SHUT),
            skin_power: SKIN_BREATHES * surface * bare,
            lung_power: LUNGS * lung * size,
            gill_power: GILLS * gill * size,
            nose: g.param(PartKind::Lung, |p| p.b),
            loops: LOOPS.powf(loops),
            pumps: PUMPS * glands * size,
            gill_soaks: GILLS_SOAK * GILL_SURFACE * gill * size,
            dung: WET_DUNG * (-share(PartKind::Gut) / DRYING_GUT).exp(),
        }
    }

    fn uncovered(&self, posture: Posture) -> f64 {
        match posture {
            Posture::Awake => self.open,
            Posture::Dormant => self.shut,
        }
    }

    /// Water that a body at `body` K loses through its skin, kg s⁻¹.
    pub fn through_skin(&self, body: f64, around: &Around, posture: Posture) -> f64 {
        if around.medium == Medium::Water {
            return 0.0;
        }
        let slowed = STILL_AIR + self.fur + self.skin;
        let lacks = (saturated_vapour(body) - around.vapour()).max(0.0);
        self.surface * self.uncovered(posture) * lacks / slowed
    }

    /// Most water that a body at `body` K can evaporate to cool itself, kg s⁻¹:
    /// from skin wet with sweat, and by panting as hard as its lungs can.
    pub fn sweats(&self, body: f64, around: &Around) -> f64 {
        if around.medium == Medium::Water {
            return 0.0;
        }
        let lacks = (saturated_vapour(body) - around.vapour()).max(0.0);
        let panted = self.lung_power / JOULES_PER_OXYGEN / (TAKEN * oxygen_held(OXYGEN_TODAY));
        (self.surface * self.open / (STILL_AIR + self.fur) + panted) * lacks
    }

    /// Temperature of a cold body that makes `heat` W and leaks `conductance`
    /// W K⁻¹, K: its wet skin cools it.
    pub fn settles_at(
        &self,
        heat: f64,
        conductance: f64,
        around: &Around,
        posture: Posture,
    ) -> f64 {
        let leaks = conductance.max(1e-12);
        let mut t = around.temperature + heat / leaks;
        if around.medium == Medium::Water {
            return t;
        }
        let k = self.surface * self.uncovered(posture) / (STILL_AIR + self.fur + self.skin);
        // Newton's method on what it gains less what it loses.
        for _ in 0..4 {
            let full = saturated_vapour(t);
            let lost = k * (full - around.vapour()).max(0.0) * LATENT_HEAT;
            let gains = heat - lost - leaks * (t - around.temperature);
            let steepness = if lost > 0.0 {
                k * full * (saturation_growth(t) - 1.0 / t) * LATENT_HEAT
            } else {
                0.0
            };
            t += gains / (leaks + steepness);
        }
        t
    }

    /// Most power that the oxygen it can take up supports, W: through its
    /// skin, and through lungs or gills.
    pub fn breathes(&self, around: &Around, posture: Posture) -> f64 {
        self.skin_breathes(around, posture)
            + match around.medium {
                Medium::Land => (self.lung_power + COLLAPSED * self.gill_power) * around.air_oxygen,
                Medium::Water => {
                    let lungs = if around.iced { 0.0 } else { self.lung_power };
                    self.gill_power * around.water_oxygen + lungs * around.air_oxygen
                }
            } / OXYGEN_TODAY
    }

    fn skin_breathes(&self, around: &Around, posture: Posture) -> f64 {
        let oxygen = match around.medium {
            Medium::Land => around.air_oxygen,
            Medium::Water => around.water_oxygen,
        };
        self.skin_power * self.uncovered(posture) * oxygen / OXYGEN_TODAY
    }

    /// Water breathed out by a body at `body` K that burns `power` W, kg s⁻¹.
    /// Its lungs bring what its skin and gills don't.
    pub fn in_breath(&self, power: f64, body: f64, around: &Around, posture: Posture) -> f64 {
        if around.medium == Medium::Water || self.lung_power <= 0.0 {
            return 0.0;
        }
        let through_lungs = (power - self.skin_breathes(around, posture))
            .clamp(0.0, self.lung_power * around.air_oxygen / OXYGEN_TODAY);
        let air =
            through_lungs / JOULES_PER_OXYGEN / (TAKEN * oxygen_held(around.air_oxygen)).max(1e-9);
        let out = body - self.nose * NOSE * (body - around.temperature).max(0.0);
        air * (saturated_vapour(out) - around.vapour()).max(0.0)
    }

    /// Water that soaks into a body in water, kg s⁻¹ (negative: is drawn out of
    /// it), when its fluids hold `fluids` g/kg of salt.
    pub fn soaks(&self, fluids: f64, around: &Around, posture: Posture) -> f64 {
        if around.medium == Medium::Land {
            return 0.0;
        }
        let skin = SKIN_SOAKS * self.bare * self.surface * self.uncovered(posture);
        (skin + self.gill_soaks) * (fluids - around.salinity)
    }
}

/// Oxygen in a m³ of air that holds `oxygen` bar of it, mol.
fn oxygen_held(oxygen: f64) -> f64 {
    oxygen * 1.0e5 / (8.314 * 293.0)
}

/// Where a body's water came from and went over its life, kg.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WaterLedger {
    /// In the body at birth, drunk since, in its food, and formed when food is
    /// burned.
    pub born: f64,
    pub drunk: f64,
    pub food: f64,
    pub made: f64,
    /// Soaked in through skin and gills, less what was drawn out.
    pub soaked: f64,
    /// Lost through the skin, in breath, to keep cool, in urine and in dung.
    pub skin: f64,
    pub breath: f64,
    pub sweat: f64,
    pub urine: f64,
    pub dung: f64,
    /// Handed to offspring.
    pub passed_on: f64,
}

impl WaterLedger {
    pub fn gained(&self) -> f64 {
        self.born + self.drunk + self.food + self.made + self.soaked
    }

    pub fn lost(&self) -> f64 {
        self.skin + self.breath + self.sweat + self.urine + self.dung + self.passed_on
    }
}

impl AnimalGenome {
    /// Shares of its nitrogen that leave as ammonia, urea and uric acid.
    pub fn waste_forms(&self) -> [f64; 3] {
        let w = 2.0 * self.waste.clamp(0.0, 1.0) as f64;
        [
            (1.0 - w).max(0.0),
            1.0 - (w - 1.0).abs(),
            (w - 1.0).max(0.0),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::super::body::Physiology;
    use super::super::genome::PartGene;
    use super::*;

    const DAY: f64 = 86_400.0;

    /// A full-grown body on land.
    fn body(g: &AnimalGenome) -> Physiology {
        let lean = g.adult_lean();
        Physiology::new(g, lean, 0.0, Medium::Land, 1.0)
    }

    fn with(mut g: AnimalGenome, kind: PartKind, change: impl Fn(&mut PartGene)) -> AnimalGenome {
        g.parts
            .iter_mut()
            .filter(|p| p.kind == kind)
            .for_each(change);
        g
    }

    #[test]
    fn skins_lose_water_as_real_ones_do() {
        let mut naked = AnimalGenome::grazer();
        naked.parts.retain(|p| p.kind != PartKind::Armour);
        let skin = |sealing: f32| {
            let g = with(naked.clone(), PartKind::Integument, |p| {
                (p.a, p.b) = (0.0, sealing)
            });
            let p = body(&g);
            let around = Around::air(298.15, 0.3);
            let w = p.water.through_skin(298.15, &around, Posture::Awake);
            // mg per cm² and hour, as it is usually measured.
            w / p.water.surface * 1e6 / 1e4 * 3600.0
        };
        // A frog loses about as much as open water, a desert lizard next to
        // nothing (Lillywhite 2006).
        let (frog, lizard) = (skin(0.0), skin(1.0));
        assert!((10.0..60.0).contains(&frog), "{frog} mg cm⁻² h⁻¹");
        assert!((0.03..0.3).contains(&lizard), "{lizard} mg cm⁻² h⁻¹");
    }

    #[test]
    fn wet_skin_settles_at_the_wet_bulb() {
        let mut naked = AnimalGenome::grazer();
        naked.parts.retain(|p| p.kind != PartKind::Armour);
        let naked = with(naked, PartKind::Integument, |p| (p.a, p.b) = (0.0, 0.0));
        let p = body(&naked);
        let at = |t: f64, humidity: f64| {
            let around = Around::air(273.15 + t, humidity);
            let settled = p
                .water
                .settles_at(0.0, p.conductance, &around, Posture::Awake);
            settled - 273.15
        };
        // Air of 25 °C at 50% has a wet bulb of 18 °C; skin that is moist but
        // not dripping stays a little above it.
        let cooled = at(25.0, 0.5);
        assert!((17.5..23.0).contains(&cooled), "{cooled} °C");
        // Nothing evaporates into air that is full, and the drier, the colder.
        assert!((at(25.0, 1.0) - 25.0).abs() < 1e-6);
        assert!(at(25.0, 0.1) < cooled);
    }

    #[test]
    fn breath_costs_what_a_deers_does() {
        let deer = AnimalGenome::browser();
        let p = body(&deer);
        let cold = Around::air(268.15, 0.8);
        let breath = |g: &AnimalGenome| {
            body(g)
                .water
                .in_breath(p.resting, 310.0, &cold, Posture::Awake)
                * DAY
        };
        let plain = breath(&with(deer.clone(), PartKind::Lung, |p| p.b = 0.0));
        let folded = breath(&with(deer.clone(), PartKind::Lung, |p| p.b = 1.0));
        // About 0.4 kg a day for 60 kg at rest; reindeer and camels win back
        // most of it (Schmidt-Nielsen 1981).
        assert!((0.15..0.8).contains(&plain), "{plain} kg/day");
        assert!(folded < 0.4 * plain, "{folded} against {plain}");
        // Its lungs carry ten times its upkeep and more.
        let top = p.water.breathes(&cold, Posture::Awake);
        assert!((8.0..30.0).contains(&(top / p.resting)), "{top} W");
        // In air with a tenth of the oxygen they carry a tenth.
        let thin = Around {
            air_oxygen: 0.021,
            ..cold
        };
        assert!((p.water.breathes(&thin, Posture::Awake) / top - 0.1).abs() < 1e-3);
    }

    #[test]
    fn kidneys_and_dung_save_water() {
        let deer = AnimalGenome::browser();
        let kidneys = |weight: f32, loops: f32| {
            let g = with(deer.clone(), PartKind::Kidney, |p| {
                (p.weight, p.a) = (weight, loops)
            });
            body(&g).water.loops
        };
        // A frog can't make urine saltier than its blood, a deer 5–10 times, a
        // hopping mouse 20 and more.
        assert!((kidneys(0.005, 0.0) - 1.0).abs() < 1e-9);
        assert!((3.0..10.0).contains(&kidneys(0.005, 0.6)));
        assert!(kidneys(0.02, 1.0) > 15.0);
        // A longer gut leaves drier dung.
        let gut = |weight: f32| {
            let g = with(deer.clone(), PartKind::Gut, |p| p.weight = weight);
            body(&g).water.dung
        };
        assert!(gut(0.3) < gut(0.1) && gut(0.1) < WET_DUNG);
    }

    #[test]
    fn water_flows_toward_the_salt() {
        let mut g = AnimalGenome::filter_feeder();
        g.fluids = 10.0;
        let p = Physiology::new(&g, g.adult_lean(), 0.0, Medium::Water, 1.0);
        let into = |salinity: f64| {
            let sea = Around::water(288.15, salinity);
            p.water.soaks(10.0, &sea, Posture::Awake)
        };
        assert!(into(0.0) > 0.0 && into(35.0) < 0.0);
        assert_eq!(into(10.0), 0.0);
        // None on land.
        let air = Around::air(288.15, 0.5);
        assert_eq!(p.water.soaks(10.0, &air, Posture::Awake), 0.0);
    }

    #[test]
    fn waste_goes_from_ammonia_through_urea_to_uric_acid() {
        let forms = |waste: f32| {
            let f = AnimalGenome {
                waste,
                ..AnimalGenome::browser()
            }
            .waste_forms();
            assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-9);
            f
        };
        assert_eq!(forms(0.0), [1.0, 0.0, 0.0]);
        assert_eq!(forms(0.5), [0.0, 1.0, 0.0]);
        assert_eq!(forms(1.0), [0.0, 0.0, 1.0]);
        assert_eq!(forms(0.25), [0.5, 0.5, 0.0]);
    }
}
