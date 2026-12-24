//! Carbon dissolved in the sea. CO₂ that enters water mostly turns into
//! bicarbonate and carbonate, so Earth's sea holds some sixty times the carbon
//! of its air and evens out most of what life, fire or volcanoes do to it.
//!
//! The sea is one well-mixed pool. It holds *carbon* and *alkalinity*, the
//! charge of its dissolved minerals that carbonates balance. The two fix how
//! much CO₂ the air above it carries at rest.

/// Carbonate in the water of a sea that neither gathers nor dissolves
/// limestone at its surface today, mol/kg (Zeebe & Wolf-Gladrow 2001).
const LIMED: f64 = 2.2e-4;
/// How long the air and the whole sea take to even out, years: gas crosses the
/// surface within a year, but the deep water comes up over centuries.
const TURNS_OVER: f64 = 300.0;

/// Sea water of one temperature and salinity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seawater {
    /// All of it, kg.
    pub mass: f64,
    /// At the surface, K.
    pub temperature: f64,
    /// Salt, kg/kg.
    pub salinity: f64,
}

/// How sea water splits what is dissolved in it.
#[derive(Clone, Copy, Debug)]
struct Constants {
    /// CO₂ that dissolves, mol kg⁻¹ bar⁻¹ (Weiss 1974).
    dissolves: f64,
    /// CO₂ to bicarbonate, and that to carbonate, mol/kg (Lueker et al. 2000).
    first: f64,
    second: f64,
    /// Boric acid to borate, mol/kg (Dickson 1990), and all the boron there
    /// is, mol/kg (Lee et al. 2010).
    borate: f64,
    boron: f64,
    /// Water to its ions, mol²/kg² (Millero 1995).
    water: f64,
}

impl Constants {
    /// Charge that borate and the ions of water balance at `acid` mol/kg of
    /// hydrogen ions, mol/kg.
    fn other_charge(&self, acid: f64) -> f64 {
        self.boron * self.borate / (self.borate + acid) + self.water / acid - acid
    }

    /// CO₂ (bar) over water of a given acidity and alkalinity (mol/kg), and
    /// the carbon in it (mol/kg). Both grow with either.
    fn at(&self, acid: f64, alkalinity: f64) -> (f64, f64) {
        let bicarbonate = self.first / acid;
        let carbonate = bicarbonate * self.second / acid;
        let charge = (alkalinity - self.other_charge(acid)).max(0.0);
        let gas = charge / (bicarbonate + 2.0 * carbonate);
        (gas / self.dissolves, gas * (1.0 + bicarbonate + carbonate))
    }

    /// Acidity at which `measure` of the CO₂ above and the carbon within
    /// reaches `target`.
    fn acidity(&self, alkalinity: f64, target: f64, measure: impl Fn(f64, f64) -> f64) -> f64 {
        // pH 14 to 0; both measures grow all the way, so halve the range.
        let (mut low, mut high) = (-14.0, 0.0);
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            let (co2, carbon) = self.at(10f64.powf(middle), alkalinity);
            if measure(co2, carbon) > target {
                high = middle;
            } else {
                low = middle;
            }
        }
        10f64.powf(0.5 * (low + high))
    }

    /// Alkalinity (mol/kg) of a sea that limestone keeps in balance under
    /// `co2` (bar).
    fn limed_alkalinity(&self, co2: f64) -> f64 {
        let gas = (self.dissolves * co2).max(1e-15);
        let acid = (self.first * self.second * gas / LIMED).sqrt();
        self.first * gas / acid + 2.0 * LIMED + self.other_charge(acid)
    }
}

impl Seawater {
    fn constants(&self) -> Constants {
        // Guard: the fits hold for liquid water up to 45 g/kg of salt.
        let t = self.temperature.clamp(271.0, 330.0);
        let s = (1_000.0 * self.salinity).clamp(0.0, 45.0);
        let (ln, h, r) = (t.ln(), t / 100.0, s.sqrt());
        let gas = -60.2409
            + 93.4517 / h
            + 23.3585 * h.ln()
            + s * (0.023_517 - 0.023_656 * h + 0.004_703_6 * h * h);
        let first = 3_633.86 / t - 61.2172 + 9.677_70 * ln - 0.011_555 * s + 0.000_115_2 * s * s;
        let second = 471.78 / t + 25.9290 - 3.169_67 * ln - 0.017_81 * s + 0.000_112_2 * s * s;
        let borate = (-8_966.90 - 2_890.53 * r - 77.942 * s + 1.728 * s * r - 0.0996 * s * s) / t
            + 148.0248
            + 137.1942 * r
            + 1.621_42 * s
            - (24.4344 + 25.085 * r + 0.2474 * s) * ln
            + 0.053_105 * r * t;
        let water = 148.9652 - 13_847.26 / t - 23.6521 * ln
            + r * (118.67 / t - 5.977 + 1.0495 * ln)
            - 0.016_15 * s;
        Constants {
            // Weiss counts pressure in atmospheres.
            dissolves: gas.exp() / 1.013_25,
            first: 10f64.powf(-first),
            second: 10f64.powf(-second),
            borate: borate.exp(),
            boron: 4.33e-4 * s / 35.0,
            water: water.exp(),
        }
    }
}

/// The carbon of all the seas.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SeaCarbon {
    /// Dissolved inorganic carbon, mol.
    pub carbon: f64,
    /// Charge of its minerals, which carbonates and borate balance, mol.
    pub alkalinity: f64,
}

impl SeaCarbon {
    /// A sea that has long been in balance with limestone and with air that
    /// holds `co2` (bar).
    pub fn settled(water: &Seawater, co2: f64) -> Self {
        let k = water.constants();
        let alkalinity = k.limed_alkalinity(co2);
        let acid = k.acidity(alkalinity, co2, |co2, _| co2);
        Self {
            carbon: k.at(acid, alkalinity).1 * water.mass,
            alkalinity: alkalinity * water.mass,
        }
    }

    /// pH of the surface under `co2` (bar).
    pub fn ph(&self, water: &Seawater, co2: f64) -> f64 {
        let k = water.constants();
        -k.acidity(self.alkalinity / water.mass, co2, |co2, _| co2)
            .log10()
    }

    /// CO₂ (bar) of the air once it and the sea have evened out, where the air
    /// holds `co2` now and a bar of it is `per_bar` mol.
    pub fn evens_out_at(&self, water: &Seawater, co2: f64, per_bar: f64) -> f64 {
        let k = water.constants();
        let alkalinity = self.alkalinity / water.mass;
        let both = |co2: f64, carbon: f64| co2 * per_bar + carbon * water.mass;
        let acid = k.acidity(alkalinity, both(co2, self.carbon / water.mass), both);
        k.at(acid, alkalinity).0
    }

    /// Lets `years` pass over a sea of which the share `open` is free of ice.
    /// Returns the change of the air's CO₂, bar; what the air loses the sea
    /// gains.
    pub fn breathe(
        &mut self,
        water: &Seawater,
        co2: f64,
        per_bar: f64,
        open: f64,
        years: f64,
    ) -> f64 {
        if water.mass <= 0.0 || open <= 0.0 {
            return 0.0;
        }
        let rest = self.evens_out_at(water, co2, per_bar);
        let change = (rest - co2) * -(-years * open / TURNS_OVER).exp_m1();
        self.carbon -= change * per_bar;
        change
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Moles of CO₂ in a bar of it on Earth.
    const EARTH: f64 = 1.8e20;

    fn sea() -> Seawater {
        Seawater {
            mass: 1.4e21,
            temperature: 290.0,
            salinity: 0.035,
        }
    }

    #[test]
    fn constants_match_the_handbook() {
        // Dickson, Sabine & Christian (2007) at 25 °C and 35 g/kg.
        let k = Seawater {
            temperature: 298.15,
            ..sea()
        }
        .constants();
        for (value, expected) in [
            ((k.dissolves * 1.013_25).ln(), -3.5617),
            (k.first.log10(), -5.8472),
            (k.second.log10(), -8.9660),
            (k.borate.ln(), -19.7964),
            (k.water.ln(), -30.434),
        ] {
            assert!((value - expected).abs() < 2e-3, "{value} vs {expected}");
        }
    }

    #[test]
    fn earths_sea_before_industry() {
        let sea = sea();
        let carbon = SeaCarbon::settled(&sea, 280e-6);
        let ph = carbon.ph(&sea, 280e-6);
        assert!((8.05..8.25).contains(&ph), "pH {ph}");
        // 38,000 Gt C in the real one, whose cold depths hold a little more.
        let gt = carbon.carbon * 12.0 / 1e15;
        assert!((31_000.0..39_000.0).contains(&gt), "{gt} Gt C");
        let charge = 1e3 * carbon.alkalinity / sea.mass;
        assert!((2.1..2.4).contains(&charge), "{charge} mmol/kg");
        // The Revelle factor: CO₂ rises some ten times faster than carbon.
        let k = sea.constants();
        let holds = |co2: f64| {
            let alkalinity = carbon.alkalinity / sea.mass;
            k.at(k.acidity(alkalinity, co2, |co2, _| co2), alkalinity).1
        };
        let (before, after) = (holds(280e-6), holds(308e-6));
        eprintln!("pH {ph:.2}, {gt:.0} Gt C, {charge:.2} mmol/kg");
        let revelle = 0.1 / (after / before - 1.0);
        eprintln!("Revelle factor {revelle:.1}");
        assert!((8.0..13.0).contains(&revelle), "Revelle factor {revelle}");
    }

    #[test]
    fn the_sea_makes_up_for_most_of_what_forests_take() {
        // 300 Gt C leave air that held 600.
        let sea = sea();
        let mut carbon = SeaCarbon::settled(&sea, 280e-6);
        let start = carbon.carbon + 280e-6 * EARTH;
        let taken = 300e15 / 12.0;
        let mut co2 = 280e-6 - taken / EARTH;
        for _ in 0..300 {
            co2 += carbon.breathe(&sea, co2, EARTH, 1.0, 10.0);
        }
        let ppm = co2 * 1e6;
        eprintln!("{ppm:.0} ppm");
        assert!((250.0..270.0).contains(&ppm), "{ppm} ppm");
        let drift = (carbon.carbon + co2 * EARTH + taken) / start - 1.0;
        assert!(drift.abs() < 1e-13, "{drift:e}");
        // Ice shuts it in.
        assert_eq!(carbon.breathe(&sea, 1e-3, EARTH, 0.0, 10.0), 0.0);
    }

    #[test]
    fn warm_seas_give_off_co2_and_early_ones_were_sour() {
        let cool = sea();
        let carbon = SeaCarbon::settled(&cool, 280e-6);
        let warm = Seawater {
            temperature: 293.0,
            ..cool
        };
        let co2 = carbon.evens_out_at(&warm, 280e-6, EARTH);
        // About 4% a degree (Takahashi et al. 1993).
        assert!((305e-6..322e-6).contains(&co2), "{co2:e}");
        // Under a tenth of a bar of CO₂, pH 6.5 to 7 (Krissansen-Totton 2018).
        let early = SeaCarbon::settled(&cool, 0.1);
        let ph = early.ph(&cool, 0.1);
        assert!((6.4..7.1).contains(&ph), "pH {ph}");
    }
}
