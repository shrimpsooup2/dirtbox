//! Dead plant matter: litter on dry ground, and in bogs, where air hardly
//! reaches it, litter that turns to peat (design §4.10, stage W2).
//!
//! In waterlogged ground litter rots at a fraction of its usual pace. What is
//! left after years sinks below the reach of air and roots and becomes peat,
//! which rots hundreds of times slower still, taking its nitrogen and phosphorus
//! with it (Clymo 1984). Peat that falls dry rots away in decades.

use crate::growth::LITTER_DECAY;
use crate::places::Place;

/// How much slower litter rots under water.
const SLOWER_WET: f64 = 0.3;
/// Bog litter that sinks into the peat, per year.
const PEAT_FORMS: f64 = 0.01;
/// Peat that rots per year at 20 °C, in wet ground and where it has drained.
const PEAT_ROTS_WET: f64 = 0.0006;
const PEAT_ROTS_DRY: f64 = 0.03;
/// Share of the litter that lies on top, where animals can pick it up: last
/// season's leaves. The rest is dead roots, wood and humus in the soil (Earth's
/// ground holds ~50 Gt C in litter, and some 800 Gt in the soil that turns over
/// within decades).
const ON_TOP: f64 = 0.06;
/// Carbon in peat, mol m⁻³ (55 kg C m⁻³).
const PEAT_CARBON: f64 = 4_600.0;

/// Dead matter in one cell, mol per m² of the whole cell.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Dead {
    /// Carbon and nitrogen in the litter on dry ground.
    pub litter: f64,
    pub litter_n: f64,
    /// Carbon and nitrogen in the litter in bogs and marshes.
    pub bog: f64,
    pub bog_n: f64,
    /// Carbon and nitrogen in the litter on lake beds.
    pub drowned: f64,
    pub drowned_n: f64,
    /// Carbon and nitrogen in peat.
    pub peat: f64,
    pub peat_n: f64,
    /// Share of the cell that was waterlogged in the last plant year.
    pub marsh: f64,
    /// Share of the cell that peat lies under.
    pub peatland: f64,
}

/// What rotted in a year, mol m⁻².
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Rotted {
    /// In the air: carbon and nitrogen.
    pub dry: f64,
    pub dry_n: f64,
    /// In waterlogged ground.
    pub wet: f64,
    pub wet_n: f64,
    /// On lake beds.
    pub under: f64,
    pub under_n: f64,
}

impl Dead {
    pub fn carbon(&self) -> f64 {
        self.litter + self.bog + self.drowned + self.peat
    }

    pub fn nitrogen(&self) -> f64 {
        self.litter_n + self.bog_n + self.drowned_n + self.peat_n
    }

    /// Thickness of the peat where there is any, m.
    pub fn peat_depth(&self) -> f64 {
        if self.peatland > 0.0 {
            self.peat / self.peatland / PEAT_CARBON
        } else {
            0.0
        }
    }

    /// Dead matter falls where the plant stood, mol m⁻².
    pub fn fall_in(&mut self, place: Place, carbon: f64, nitrogen: f64) {
        let (c, n) = match place {
            Place::Ground | Place::Shore => (&mut self.litter, &mut self.litter_n),
            Place::Marsh => (&mut self.bog, &mut self.bog_n),
            Place::Shallows => (&mut self.drowned, &mut self.drowned_n),
        };
        *c += carbon;
        *n += nitrogen;
    }

    /// Dead matter falls evenly on wet and dry ground.
    pub fn fall(&mut self, carbon: f64, nitrogen: f64) {
        self.bog += carbon * self.marsh;
        self.bog_n += nitrogen * self.marsh;
        self.litter += carbon * (1.0 - self.marsh);
        self.litter_n += nitrogen * (1.0 - self.marsh);
    }

    /// Carbon in the litter that lies on the surface of one place, mol per m² of
    /// cell.
    pub fn lies_on(&self, place: Place) -> f64 {
        ON_TOP
            * match place {
                Place::Ground | Place::Shore => self.litter,
                Place::Marsh => self.bog,
                Place::Shallows => self.drowned,
            }
    }

    /// Takes up to `amount` of the carbon in one place's litter, with its
    /// nitrogen. Returns what was taken.
    pub fn take(&mut self, place: Place, amount: f64) -> (f64, f64) {
        let (c, n) = match place {
            Place::Ground | Place::Shore => (&mut self.litter, &mut self.litter_n),
            Place::Marsh => (&mut self.bog, &mut self.bog_n),
            Place::Shallows => (&mut self.drowned, &mut self.drowned_n),
        };
        if *c <= 0.0 || amount <= 0.0 {
            return (0.0, 0.0);
        }
        // Guard: never more than is there.
        let share = (amount / *c).min(1.0);
        let taken = (*c * share, *n * share);
        *c -= taken.0;
        *n -= taken.1;
        taken
    }

    /// The bogs' borders shift: `marsh` is their share of the cell now. Litter
    /// goes with the ground it lies on; peat stays, and what falls dry rots.
    pub fn shift(&mut self, marsh: f64) {
        let was = self.marsh;
        if marsh < was {
            let share = (was - marsh) / was;
            let (c, n) = (self.bog * share, self.bog_n * share);
            self.bog -= c;
            self.bog_n -= n;
            self.litter += c;
            self.litter_n += n;
        } else if marsh > was {
            let share = (marsh - was) / (1.0 - was);
            let (c, n) = (self.litter * share, self.litter_n * share);
            self.litter -= c;
            self.litter_n -= n;
            self.bog += c;
            self.bog_n += n;
        }
        self.marsh = marsh;
        self.peatland = self.peatland.max(marsh);
    }

    /// A year of rotting. `dry_rate` is how fast litter rots on dry ground per
    /// year; `warmth` how much faster than at 20 °C things rot in bogs.
    pub fn rot(&mut self, dry_rate: f64, warmth: f64) -> Rotted {
        let mut out = Rotted::default();
        let gone = 1.0 - (-dry_rate).exp();
        out.dry = self.litter * gone;
        out.dry_n = self.litter_n * gone;
        self.litter -= out.dry;
        self.litter_n -= out.dry_n;

        let rots = LITTER_DECAY * SLOWER_WET * warmth;
        let leaves = 1.0 - (-(rots + PEAT_FORMS)).exp();
        let sinks = PEAT_FORMS / (rots + PEAT_FORMS);
        let (c, n) = (self.bog * leaves, self.bog_n * leaves);
        self.bog -= c;
        self.bog_n -= n;
        out.wet = c * (1.0 - sinks);
        out.wet_n = n * (1.0 - sinks);

        if self.peatland > 0.0 {
            let wet = (self.marsh / self.peatland).min(1.0);
            let slow = wet * (1.0 - (-PEAT_ROTS_WET * warmth).exp());
            let drained = 1.0 - (-PEAT_ROTS_DRY * warmth).exp();
            let fast = (1.0 - wet) * drained;
            out.wet += self.peat * slow;
            out.wet_n += self.peat_n * slow;
            out.dry += self.peat * fast;
            out.dry_n += self.peat_n * fast;
            self.peat -= self.peat * (slow + fast);
            self.peat_n -= self.peat_n * (slow + fast);
            // Drained peat wastes away from its edges.
            self.peatland -= (self.peatland - self.marsh).max(0.0) * drained;
        }
        self.peat += c * sinks;
        self.peat_n += n * sinks;

        let gone = 1.0 - (-rots).exp();
        out.under = self.drowned * gone;
        out.under_n = self.drowned_n * gone;
        self.drowned -= out.under;
        self.drowned_n -= out.under_n;
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `years` of 25 mol C m⁻² of litter a year on waterlogged ground.
    fn bog(years: usize, celsius: f64) -> Dead {
        let warmth = 2f64.powf((celsius - 20.0) / 10.0);
        let mut d = Dead::default();
        d.shift(1.0);
        for _ in 0..years {
            d.fall(25.0, 0.5);
            d.rot(LITTER_DECAY * warmth, warmth);
        }
        d
    }

    #[test]
    fn cold_bogs_build_metres_of_peat_in_millennia() {
        let north = bog(8_000, 5.0);
        // Northern bogs hold 2–5 m after the 8,000 years since the ice.
        assert!(
            (1.5..7.0).contains(&north.peat_depth()),
            "{}",
            north.peat_depth()
        );
        // They gain 20–30 g of carbon per m² a year in their youth.
        let young = (bog(2_000, 5.0).peat - bog(1_000, 5.0).peat) * 12.0 / 1_000.0;
        assert!((10.0..60.0).contains(&young), "{young} g/yr");
        // The tropics rot faster, so the same litter leaves less.
        assert!(bog(8_000, 26.0).peat_depth() < 0.5 * north.peat_depth());
    }

    #[test]
    fn drained_peat_rots_away_and_nothing_is_lost() {
        let mut d = bog(3_000, 10.0);
        let (c, n) = (d.carbon(), d.nitrogen());
        let wet = d.peat;
        d.shift(0.2);
        let mut out = Rotted::default();
        for _ in 0..150 {
            let r = d.rot(0.3, 0.5);
            out.dry += r.dry + r.wet;
            out.dry_n += r.dry_n + r.wet_n;
        }
        assert!(d.peat < 0.4 * wet && d.peatland < 0.4, "{d:?}");
        assert!(((d.carbon() + out.dry) / c - 1.0).abs() < 1e-12);
        assert!(((d.nitrogen() + out.dry_n) / n - 1.0).abs() < 1e-12);
    }
}
