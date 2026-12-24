//! Animal genomes: a list of body parts plus life-history genes (design §7.2,
//! §7.3). Parts can be duplicated, changed or lost by mutation, which is the
//! main road to new kinds of bodies.

use dirtbox_core::Rng;

use super::brain::BrainGene;

/// Share of mutations that change the brain of an animal that has one (a third
/// of a mammal's genes are at work mainly there).
const BRAINY: f64 = 0.35;
/// Chance that a structural mutation wires up the neurons of an animal that has
/// had no brain.
const WAKES: f64 = 0.1;

/// What a body part does. Every part has mass, upkeep and a build cost; what
/// it is good for comes from physics, not from rules about its kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PartKind {
    /// Takes in food. `a`: gape (bite size); `b`: 0 = biting, 1 = filtering water.
    Mouth,
    /// Digests food. `a`: cellulase (fibre-digesting partners), `b`: protease
    /// and lipase (for animal food). Longer guts (more mass) digest more slowly
    /// but more completely.
    Gut,
    /// Force and power for moving.
    Muscle,
    /// Swims (efficient in water, useless on land).
    Fin,
    /// Walks (efficient on land, poor in water).
    Leg,
    /// Beats in water; works only for tiny bodies.
    Cilia,
    /// Holds the body up and gives muscles levers; needed more on land and in
    /// strong gravity.
    Skeleton,
    /// Stores energy as fat.
    Fat,
    /// Skin, fur or feathers. `a`: thickness, which insulates; `b`: how well it
    /// is sealed with wax, scales or horn, which keeps water in and shuts
    /// oxygen out.
    Integument,
    /// Shell or plates: protection (and weight). A body that sits still can
    /// draw back behind them.
    Armour,
    /// Sees: the bigger the eyes, the further.
    Eye,
    /// Smells: the more skin it has for it, the further.
    Chemoreceptor,
    /// The tissue that a brain runs on; very costly per gram.
    Neural,
    /// Makes offspring.
    Gonad,
    /// Takes oxygen from the air. `b`: folds of the nose, which take water back
    /// from the breath.
    Lung,
    /// Takes oxygen from water, and collapses in air. `b`: cells that pump salt.
    Gill,
    /// Makes urine. `a`: long loops that concentrate it; `b`: glands that shed
    /// salt without water.
    Kidney,
}

impl PartKind {
    pub const ALL: [PartKind; 17] = [
        PartKind::Mouth,
        PartKind::Gut,
        PartKind::Muscle,
        PartKind::Fin,
        PartKind::Leg,
        PartKind::Cilia,
        PartKind::Skeleton,
        PartKind::Fat,
        PartKind::Integument,
        PartKind::Armour,
        PartKind::Eye,
        PartKind::Chemoreceptor,
        PartKind::Neural,
        PartKind::Gonad,
        PartKind::Lung,
        PartKind::Gill,
        PartKind::Kidney,
    ];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            PartKind::Mouth => "mouth",
            PartKind::Gut => "gut",
            PartKind::Muscle => "muscle",
            PartKind::Fin => "fins",
            PartKind::Leg => "legs",
            PartKind::Cilia => "cilia",
            PartKind::Skeleton => "skeleton",
            PartKind::Fat => "fat store",
            PartKind::Integument => "skin",
            PartKind::Armour => "armour",
            PartKind::Eye => "eyes",
            PartKind::Chemoreceptor => "smell",
            PartKind::Neural => "neurons",
            PartKind::Gonad => "gonads",
            PartKind::Lung => "lungs",
            PartKind::Gill => "gills",
            PartKind::Kidney => "kidneys",
        }
    }

    /// Upkeep at rest, W per kg of the part, for a 1 kg body at its working
    /// temperature (brain, kidneys and gut are costly; fat and bone almost
    /// free).
    pub fn upkeep(self) -> f64 {
        match self {
            PartKind::Mouth => 1.0,
            PartKind::Gut => 6.0,
            PartKind::Muscle => 1.2,
            PartKind::Fin | PartKind::Leg | PartKind::Cilia => 1.0,
            PartKind::Skeleton => 0.3,
            PartKind::Fat => 0.05,
            PartKind::Integument => 0.5,
            PartKind::Armour => 0.1,
            PartKind::Eye => 4.0,
            PartKind::Chemoreceptor => 3.0,
            PartKind::Neural => 15.0,
            PartKind::Gonad => 2.0,
            PartKind::Lung => 2.0,
            PartKind::Gill => 3.0,
            PartKind::Kidney => 20.0,
        }
    }
}

/// One part: its kind, its share of adult body mass (relative weight), and
/// two kind-specific parameters (0–1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PartGene {
    pub kind: PartKind,
    pub weight: f32,
    pub a: f32,
    pub b: f32,
}

#[derive(Clone, Debug, PartialEq)]
pub struct AnimalGenome {
    pub parts: Vec<PartGene>,
    /// Adult body mass, kg.
    pub adult_mass: f32,
    /// Mass at birth or hatching, kg.
    pub offspring_mass: f32,
    /// Share of adult mass at which breeding starts.
    pub maturity: f32,
    /// How fast it grows, in the egg and after, relative to a typical animal of
    /// its size.
    pub growth_rate: f32,
    /// 0 = cold-blooded (body at the surroundings' temperature), 1 = warm-blooded
    /// (keeps 37 °C, at a high metabolic cost).
    pub endothermy: f32,
    /// Best working temperature for a cold-blooded body, K.
    pub temp_optimum: f32,
    /// Energy put into repairing damage, 0–1: slows ageing, costs upkeep.
    pub repair: f32,
    /// How it moves when it has no brain: share of time moving, and how often
    /// it turns (random-walk forager).
    pub activity: f32,
    pub turning: f32,
    /// Salt in its body fluids, g/kg (sea water has 35, vertebrates about 10).
    pub fluids: f32,
    /// How it gets rid of nitrogen: 0 as ammonia, 0.5 as urea, 1 as uric acid.
    pub waste: f32,
    /// Share of its body water that it can lose and live.
    pub drying: f32,
    /// How much of that is left when it shuts down and waits for water: 0 for
    /// never, 1 for at once.
    pub dormancy: f32,
    /// How fast its liver takes poisons apart, 0–1. The enzymes cost upkeep.
    pub detox: f32,
    pub brain: BrainGene,
}

impl AnimalGenome {
    /// Mass share of each part kind (normalised over the parts present).
    pub fn shares(&self) -> [f64; PartKind::ALL.len()] {
        let mut s = [0.0; PartKind::ALL.len()];
        for p in &self.parts {
            s[p.kind.index()] += p.weight.max(0.0) as f64;
        }
        let total: f64 = s.iter().sum::<f64>().max(1e-12);
        s.map(|x| x / total)
    }

    /// Upkeep of the machinery that builds tissue at its pace, relative to a
    /// typical body's. Salmon given extra growth hormone grow 2.8 times as fast
    /// and burn half as much again at rest (Cook et al. 2000).
    pub fn growth_upkeep(&self) -> f64 {
        (self.growth_rate as f64).max(0.0).powf(0.4)
    }

    /// Mass-weighted mean of a parameter over parts of one kind (0 if none).
    pub fn param(&self, kind: PartKind, which: fn(&PartGene) -> f32) -> f64 {
        let (mut sum, mut w) = (0.0, 0.0);
        for p in self.parts.iter().filter(|p| p.kind == kind) {
            sum += which(p) as f64 * p.weight as f64;
            w += p.weight as f64;
        }
        if w > 0.0 { sum / w } else { 0.0 }
    }

    pub fn has(&self, kind: PartKind) -> bool {
        self.parts.iter().any(|p| p.kind == kind && p.weight > 0.0)
    }

    /// A small cold-blooded grazer of soft plants: a land snail or slug.
    pub fn grazer() -> Self {
        AnimalGenome {
            parts: vec![
                part(PartKind::Mouth, 0.03, 0.3, 0.0),
                part(PartKind::Gut, 0.15, 0.4, 0.1),
                // A muscular foot: it crawls, it has no legs.
                part(PartKind::Muscle, 0.4, 0.0, 0.0),
                part(PartKind::Skeleton, 0.05, 0.0, 0.0),
                part(PartKind::Fat, 0.1, 0.0, 0.0),
                // Moist, bare skin under a shell that it can draw back into.
                part(PartKind::Integument, 0.1, 0.1, 0.0),
                part(PartKind::Armour, 0.12, 0.0, 0.0),
                part(PartKind::Chemoreceptor, 0.01, 0.0, 0.0),
                part(PartKind::Neural, 0.005, 0.0, 0.0),
                part(PartKind::Gonad, 0.04, 0.0, 0.0),
                part(PartKind::Lung, 0.005, 0.0, 0.0),
                part(PartKind::Kidney, 0.005, 0.0, 0.0),
            ],
            adult_mass: 0.02,
            offspring_mass: 0.0002,
            maturity: 0.5,
            growth_rate: 1.0,
            endothermy: 0.0,
            temp_optimum: 290.0,
            repair: 0.3,
            // A few metres a night (snails mostly sit and rasp).
            activity: 0.05,
            turning: 0.5,
            fluids: 7.0,
            waste: 1.0,
            // Land snails live after losing more than half of their water, and
            // sit droughts out behind a sealed door.
            drying: 0.55,
            dormancy: 0.5,
            detox: 0.3,
            brain: BrainGene::default(),
        }
    }

    /// A hare-sized browser built for the desert: its kidneys, nose, tight skin
    /// and long gut keep so much of its water that it need never drink.
    pub fn desert_hare() -> Self {
        let mut g = AnimalGenome {
            adult_mass: 3.0,
            offspring_mass: 0.2,
            ..Self::browser()
        };
        for p in &mut g.parts {
            match p.kind {
                PartKind::Kidney => (p.weight, p.a) = (0.01, 1.0),
                PartKind::Lung => p.b = 1.0,
                PartKind::Integument => p.b = 0.9,
                PartKind::Gut => p.weight = 0.25,
                _ => {}
            }
        }
        g
    }

    /// A warm-blooded browser with fibre-digesting gut partners, deer-sized.
    pub fn browser() -> Self {
        AnimalGenome {
            parts: vec![
                part(PartKind::Mouth, 0.02, 0.5, 0.0),
                part(PartKind::Gut, 0.15, 0.8, 0.1),
                part(PartKind::Muscle, 0.4, 0.0, 0.0),
                part(PartKind::Leg, 0.08, 0.0, 0.0),
                part(PartKind::Skeleton, 0.12, 0.0, 0.0),
                part(PartKind::Fat, 0.08, 0.0, 0.0),
                part(PartKind::Integument, 0.08, 0.5, 0.5),
                part(PartKind::Eye, 0.003, 0.0, 0.0),
                part(PartKind::Chemoreceptor, 0.002, 0.0, 0.0),
                part(PartKind::Neural, 0.004, 0.0, 0.0),
                part(PartKind::Gonad, 0.02, 0.0, 0.0),
                part(PartKind::Lung, 0.01, 0.0, 0.5),
                part(PartKind::Kidney, 0.005, 0.6, 0.0),
            ],
            adult_mass: 60.0,
            offspring_mass: 4.0,
            maturity: 0.7,
            growth_rate: 1.0,
            endothermy: 1.0,
            temp_optimum: 310.0,
            repair: 0.5,
            // Walking ~3% of the day: a few km, as deer do (Garland 1983).
            activity: 0.03,
            turning: 0.3,
            fluids: 10.0,
            waste: 0.5,
            drying: 0.3,
            dormancy: 0.0,
            detox: 0.3,
            brain: BrainGene::default(),
        }
    }

    /// A small filter feeder that strains plankton from water (a sponge- or
    /// rotifer-like first animal).
    pub fn filter_feeder() -> Self {
        AnimalGenome {
            parts: vec![
                part(PartKind::Mouth, 0.1, 0.2, 1.0),
                part(PartKind::Gut, 0.2, 0.0, 0.5),
                part(PartKind::Muscle, 0.15, 0.0, 0.0),
                part(PartKind::Cilia, 0.1, 0.0, 0.0),
                part(PartKind::Skeleton, 0.1, 0.0, 0.0),
                part(PartKind::Fat, 0.1, 0.0, 0.0),
                part(PartKind::Integument, 0.2, 0.0, 0.0),
                part(PartKind::Gonad, 0.05, 0.0, 0.0),
                part(PartKind::Gill, 0.02, 0.0, 0.0),
            ],
            adult_mass: 0.001,
            offspring_mass: 0.000_02,
            maturity: 0.5,
            growth_rate: 1.0,
            endothermy: 0.0,
            temp_optimum: 288.0,
            repair: 0.2,
            activity: 0.1,
            turning: 0.8,
            // As salty as the sea, so that no water flows either way.
            fluids: 35.0,
            waste: 0.0,
            drying: 0.3,
            dormancy: 0.0,
            detox: 0.0,
            brain: BrainGene::default(),
        }
    }

    /// A snail with the instincts that the nursery raised for it.
    pub fn snail() -> Self {
        Self::grazer().with_instincts(include_str!("instincts/snail.brain"))
    }

    /// A deer with the instincts that the nursery raised for it.
    pub fn deer() -> Self {
        Self::browser().with_instincts(include_str!("instincts/deer.brain"))
    }

    /// A desert hare, which has a deer's instincts.
    pub fn hare() -> Self {
        Self::desert_hare().with_instincts(include_str!("instincts/deer.brain"))
    }

    /// The same body with a brain that is written down (see
    /// [`BrainGene::read`]).
    fn with_instincts(self, brain: &str) -> Self {
        Self {
            brain: BrainGene::read(brain).expect("the brains that come along can be read"),
            ..self
        }
    }

    /// A copy with one or two changes: a part's size or parameters, a life
    /// history gene, or (structural) a part duplicated or lost; or a change to
    /// the brain, which takes many genes to build.
    pub fn mutant(&self, rng: &mut Rng, structural: bool) -> AnimalGenome {
        let mut g = self.clone();
        if !g.brain.is_empty() && rng.chance(BRAINY) {
            g.brain.mutate(rng, structural);
            return g;
        }
        if structural && !g.parts.is_empty() {
            let k = rng.below(g.parts.len() as u64) as usize;
            if rng.chance(0.6) {
                // Duplicate a part; the copy is free to diverge.
                let mut copy = g.parts[k];
                copy.weight *= 0.5;
                g.parts[k].weight *= 0.5;
                g.parts.push(copy);
            } else if g.parts.len() > 3 {
                g.parts.remove(k);
            }
            if rng.chance(0.2) {
                // A brand-new part, small at first.
                let kind = PartKind::ALL[rng.below(PartKind::ALL.len() as u64) as usize];
                g.parts
                    .push(part(kind, 0.01, rng.f64() as f32, rng.f64() as f32));
            }
            if g.brain.is_empty() && g.has(PartKind::Neural) && rng.chance(WAKES) {
                g.brain = BrainGene::random(rng, 3);
            }
            return g;
        }
        let n = |rng: &mut Rng, sd: f64| (rng.normal() * sd) as f32;
        let logn = |v: f32, rng: &mut Rng, sd: f64| (v as f64 * (rng.normal() * sd).exp()) as f32;
        for _ in 0..1 + rng.below(2) {
            match rng.below(13) {
                0..=2 if !g.parts.is_empty() => {
                    let k = rng.below(g.parts.len() as u64) as usize;
                    let p = &mut g.parts[k];
                    match rng.below(3) {
                        0 => p.weight = logn(p.weight, rng, 0.15).clamp(1e-4, 10.0),
                        1 => p.a = (p.a + n(rng, 0.06)).clamp(0.0, 1.0),
                        _ => p.b = (p.b + n(rng, 0.06)).clamp(0.0, 1.0),
                    }
                }
                3 => g.adult_mass = logn(g.adult_mass, rng, 0.15).clamp(1e-6, 1e5),
                4 => {
                    g.offspring_mass =
                        logn(g.offspring_mass, rng, 0.15).clamp(1e-7, 0.5 * g.adult_mass);
                }
                5 => g.maturity = (g.maturity + n(rng, 0.04)).clamp(0.1, 0.95),
                6 => g.growth_rate = logn(g.growth_rate, rng, 0.1).clamp(0.1, 5.0),
                7 => g.endothermy = (g.endothermy + n(rng, 0.05)).clamp(0.0, 1.0),
                8 => {
                    if rng.chance(0.5) {
                        g.temp_optimum = (g.temp_optimum + n(rng, 2.0)).clamp(260.0, 320.0);
                    } else {
                        g.repair = (g.repair + n(rng, 0.05)).clamp(0.0, 1.0);
                    }
                }
                9 => match rng.below(2) {
                    0 => g.fluids = logn(g.fluids, rng, 0.1).clamp(2.0, 60.0),
                    _ => g.waste = (g.waste + n(rng, 0.06)).clamp(0.0, 1.0),
                },
                10 => match rng.below(2) {
                    0 => g.drying = (g.drying + n(rng, 0.04)).clamp(0.1, 0.9),
                    _ => g.dormancy = (g.dormancy + n(rng, 0.06)).clamp(0.0, 1.0),
                },
                11 => g.detox = (g.detox + n(rng, 0.08)).clamp(0.0, 1.0),
                _ => {
                    if rng.chance(0.5) {
                        g.activity = (g.activity + n(rng, 0.05)).clamp(0.0, 1.0);
                    } else {
                        g.turning = (g.turning + n(rng, 0.05)).clamp(0.0, 1.0);
                    }
                }
            }
        }
        g.offspring_mass = g.offspring_mass.min(0.5 * g.adult_mass);
        g
    }

    /// How different two genomes are (0 = identical).
    pub fn distance(&self, o: &AnimalGenome) -> f64 {
        let a = self.shares();
        let b = o.shares();
        let parts: f64 = a.iter().zip(&b).map(|(x, y)| (x - y).abs()).sum();
        let ln = |x: f32, y: f32| ((x.max(1e-12) / y.max(1e-12)) as f64).ln().abs();
        parts * 3.0
            + ln(self.adult_mass, o.adult_mass)
            + ln(self.offspring_mass, o.offspring_mass) * 0.5
            + (self.endothermy - o.endothermy).abs() as f64
            + ((self.temp_optimum - o.temp_optimum).abs() / 10.0) as f64
            + (self.activity - o.activity).abs() as f64
            + ln(self.fluids, o.fluids)
            + ((self.waste - o.waste).abs()
                + (self.drying - o.drying).abs()
                + (self.dormancy - o.dormancy).abs()
                + (self.detox - o.detox).abs()) as f64
            + self.brain.distance(&o.brain)
    }
}

fn part(kind: PartKind, weight: f32, a: f32, b: f32) -> PartGene {
    PartGene { kind, weight, a, b }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shares_sum_to_one_and_mutants_stay_sane() {
        let mut rng = Rng::from_seed(1);
        let mut g = AnimalGenome::browser();
        for i in 0..3000 {
            g = g.mutant(&mut rng, i % 10 == 0);
            let s = g.shares();
            assert!((s.iter().sum::<f64>() - 1.0).abs() < 1e-9);
            assert!(g.offspring_mass <= 0.5 * g.adult_mass);
            assert!(!g.parts.is_empty());
        }
        assert!(g.distance(&AnimalGenome::browser()) > 0.0);
    }

    #[test]
    fn the_kinds_that_can_be_released_have_brains_that_work() {
        for g in [
            AnimalGenome::snail(),
            AnimalGenome::deer(),
            AnimalGenome::hare(),
        ] {
            assert!(!g.brain.is_empty() && g.has(PartKind::Neural));
            assert!(!g.brain.synapses.is_empty());
        }
    }
}
