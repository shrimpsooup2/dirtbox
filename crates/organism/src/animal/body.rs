//! Body physics and physiology derived from an animal's parts and its current
//! size (design §7.4, §7.5). All rates are SI: W, J, kg, mol C, s.

use super::genome::{AnimalGenome, PartKind};
use super::water::Waterworks;

/// What there is to eat.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FoodKind {
    /// Living leaves of producer cohorts.
    Leaves,
    /// Dead plant matter on the ground.
    Litter,
    /// Microbial mats and plankton.
    Microbes,
}

impl FoodKind {
    pub const ALL: [FoodKind; 3] = [FoodKind::Leaves, FoodKind::Litter, FoodKind::Microbes];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            FoodKind::Leaves => "leaves",
            FoodKind::Litter => "litter",
            FoodKind::Microbes => "microbes",
        }
    }

    /// Carbon shares of sugars, fat, fibre and lignin in the part of the food
    /// that isn't protein (protein comes from the food's real nitrogen).
    fn non_protein(self) -> [f64; 4] {
        match self {
            FoodKind::Leaves => [0.28, 0.06, 0.60, 0.06],
            FoodKind::Litter => [0.05, 0.03, 0.60, 0.32],
            FoodKind::Microbes => [0.45, 0.30, 0.25, 0.0],
        }
    }

    /// Carbon shares of each component, for food holding `n_per_c` mol N per
    /// mol C. Protein carries all of the nitrogen, so eating keeps nitrogen
    /// exact.
    pub fn composition(self, n_per_c: f64) -> [f64; COMPONENTS] {
        let protein = (n_per_c.max(0.0) * PROTEIN_C_PER_N).min(0.95);
        let [s, f, fi, l] = self.non_protein();
        let rest = 1.0 - protein;
        let mut c = [0.0; COMPONENTS];
        c[SUGAR] = s * rest;
        c[PROTEIN] = protein;
        c[FAT] = f * rest;
        c[FIBRE] = fi * rest;
        c[LIGNIN] = l * rest;
        c
    }
}

/// Sugars and starch, protein, fat, fibre (cellulose), lignin.
pub const COMPONENTS: usize = 5;
pub const SUGAR: usize = 0;
pub const PROTEIN: usize = 1;
pub const FAT: usize = 2;
pub const FIBRE: usize = 3;
pub const LIGNIN: usize = 4;

/// Energy an animal gets from each absorbed component, J per mol C: sugars
/// ~470 kJ (15.7 kJ/g), fat ~577 kJ (37 kJ/g at 77% carbon), protein ~430 kJ
/// (19 kJ/g, before the cost of getting rid of its nitrogen), fibre fermented
/// to fatty acids by gut partners like sugar, lignin nothing.
pub const ENERGY_PER_C: [f64; COMPONENTS] = [
    SUGAR_J_PER_C,
    PROTEIN_J_PER_C,
    FAT_J_PER_C,
    SUGAR_J_PER_C,
    0.0,
];
pub const SUGAR_J_PER_C: f64 = 470e3;
pub const PROTEIN_J_PER_C: f64 = 430e3;
pub const FAT_J_PER_C: f64 = 577e3;
/// Carbon per nitrogen in protein.
pub const PROTEIN_C_PER_N: f64 = 3.2;
/// Lean (structural) tissue, per kg wet: carbon and nitrogen (muscle is ~20%
/// protein). Its nitrogen comes in protein; the rest of its carbon from sugar.
pub const LEAN_C_PER_KG: f64 = 8.3;
pub const LEAN_N_PER_KG: f64 = 2.1;
pub const LEAN_PROTEIN_C: f64 = LEAN_N_PER_KG * PROTEIN_C_PER_N;
pub const LEAN_SUGAR_C: f64 = LEAN_C_PER_KG - LEAN_PROTEIN_C;
/// Energy held in a kg of lean tissue (what breaking it down returns), J.
pub const LEAN_J_PER_KG: f64 = LEAN_PROTEIN_C * PROTEIN_J_PER_C + LEAN_SUGAR_C * SUGAR_J_PER_C;
/// Energy burned to build a kg of lean tissue, on top of what it holds, J.
pub const BUILD_J_PER_KG: f64 = 2.0e6;
/// Fat tissue: kg per mol C of stored fat (77% carbon by mass).
pub const FAT_KG_PER_C: f64 = 0.012 / 0.77;
/// Share of sugar energy kept when it is turned into fat.
pub const LIPOGENESIS: f64 = 0.8;
/// Glycogen (stored sugar) a body holds per kg of lean tissue, mol C.
pub const GLYCOGEN_PER_KG: f64 = 0.5;
/// Free amino acids a body holds per kg of lean tissue, mol C.
pub const AMINO_PER_KG: f64 = 0.15;
/// Density of fat, kg m⁻³.
const FAT_DENSITY: f64 = 900.0;
/// Depth of the flesh that a cold body lets cool, m for a body of 1 kg (2 cm in
/// a person).
const SHELL: f64 = 0.006;
/// Warm-blooded body temperature, K.
pub const BODY_TEMPERATURE: f64 = 310.0;
/// Upkeep of a cold-blooded body at its best temperature, relative to a warm
/// one of the same build (reptiles and invertebrates run 5–10× slower).
pub const ECTOTHERM_FACTOR: f64 = 0.12;
/// Power muscle can deliver while working aerobically, W per kg of muscle.
const MUSCLE_POWER: f64 = 40.0;
/// Share of that which becomes work.
const MUSCLE_YIELDS: f64 = 0.2;
/// Density of water, kg m⁻³, and the drag coefficient of a body's skin in it.
const WATER_DENSITY: f64 = 1000.0;
const SKIN_DRAG: f64 = 0.01;
/// Upkeep of a body of 1 kg, relative to that of its parts on their own: with
/// it, a deer comes out on Kleiber's line, 3.4 W per kg^¾.
const CELLS_BURN: f64 = 1.7;
/// Extra upkeep of cells that survive losing all of their water, relative to
/// others: they make protective sugars and proteins.
const SPARED_BY_DRYING: f64 = 0.2;

/// How far eyes make out what grows and where water lies in daylight, m for 1 kg
/// of them: detail goes with their width (a deer sees a kilometre far).
const SEES: f64 = 2000.0;
/// How far a nose smells it, m for 1 kg of its lining: what it catches goes with
/// the area (a deer 200 m, a snail 3 m).
const SMELLS: f64 = 800.0;
/// Poison that a liver takes apart, relative to what is in the body, per J that
/// each kg of body burns, for one with few enzymes for it and as many again as
/// come with the gene; and the upkeep of those, relative to the body's.
const LIVER: f64 = 5e-5;
const LIVER_AT_LEAST: f64 = 0.2;
const LIVER_UPKEEP: f64 = 0.1;

/// Where the body is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Medium {
    Water,
    Land,
}

/// A body's working numbers at its current size.
#[derive(Clone, Debug)]
pub struct Physiology {
    /// Mass share of each part kind among lean tissue.
    pub lean_shares: [f64; PartKind::ALL.len()],
    /// Total body mass, kg.
    pub mass: f64,
    /// Resting upkeep at the body's best temperature, W (warm-blooded bodies
    /// at 37 °C; cold-blooded ones at their optimum).
    pub resting: f64,
    /// Thermal conductance to the surroundings, W K⁻¹.
    pub conductance: f64,
    /// Cost of transport in this medium, J per kg per m (0 if it can't move).
    pub transport_cost: f64,
    /// Drag of the water, W at 1 m/s (it grows with the cube of the speed).
    pub drag: f64,
    /// Fastest sustainable speed, m s⁻¹ (0 if it can't move in this medium).
    pub top_speed: f64,
    /// Most food carbon the gut holds, mol C.
    pub gut_capacity: f64,
    /// Mean time food spends in the gut, s.
    pub transit: f64,
    /// Fastest intake when food is everywhere (biting and chewing), mol C s⁻¹.
    pub bite_rate: f64,
    /// Water strained of food per second when filtering, m³ s⁻¹.
    pub clearance: f64,
    /// Share of each component absorbed.
    pub absorption: [f64; COMPONENTS],
    /// How high it can reach to eat, m.
    pub reach: f64,
    /// Most glycogen (mol C), free amino acids (mol C) and fat (mol C) it
    /// can store.
    pub glycogen_capacity: f64,
    pub amino_capacity: f64,
    pub fat_capacity: f64,
    /// How far it sees in daylight and how far it smells, m (0 without the
    /// organs).
    pub sight: f64,
    pub smell: f64,
    /// Neural tissue, kg per kg^¾ of body.
    pub nerves: f64,
    /// Share of the poison in its body that the liver takes apart at rest, s⁻¹.
    pub liver: f64,
    /// What it can do with water, salt and oxygen.
    pub water: Waterworks,
}

impl Physiology {
    /// `lean` is the lean (structural) mass, kg; `fat` the stored fat, mol C;
    /// `gravity` relative to Earth's.
    pub fn new(g: &AnimalGenome, lean: f64, fat: f64, medium: Medium, gravity: f64) -> Self {
        let shares = g.shares();
        let fat_gene = shares[PartKind::Fat.index()];
        let lean_total = (1.0 - fat_gene).max(1e-6);
        let mut lean_shares = shares.map(|s| s / lean_total);
        lean_shares[PartKind::Fat.index()] = 0.0;
        let share = |k: PartKind| lean_shares[k.index()];
        let lean = lean.max(1e-9);
        let fat_kg = fat.max(0.0) * FAT_KG_PER_C;
        let mass = lean + fat_kg;

        // Cells of big bodies run slower (their supply networks limit them,
        // ~M^-1/4), so whole-body upkeep goes as M^3/4 (Kleiber). Repair of
        // damage adds to it, and so does protecting cells from drying out.
        let per_kg: f64 = PartKind::ALL.iter().map(|&k| share(k) * k.upkeep()).sum();
        let warm = g.endothermy as f64;
        let resting = CELLS_BURN
            * g.growth_upkeep()
            * per_kg
            * lean.powf(0.75)
            * (ECTOTHERM_FACTOR + (1.0 - ECTOTHERM_FACTOR) * warm)
            * (1.0 + 0.3 * g.repair as f64)
            * (1.0 + SPARED_BY_DRYING * g.drying as f64)
            * (1.0 + LIVER_UPKEEP * g.detox as f64);

        // Heat leaks through the skin (area ~0.1·M^2/3 m²) across a boundary
        // layer, fur or feathers (still air in a pelt conducts ~0.04 W m⁻¹ K⁻¹),
        // fat (0.2), and the outer flesh (0.5), from which a cold body draws
        // its blood. Wet fur hardly insulates, and water draws heat 25× faster.
        let area = 0.1 * mass.powf(2.0 / 3.0);
        let integument = share(PartKind::Integument);
        let pelt = 0.05
            * g.param(PartKind::Integument, |p| p.a)
            * (integument / 0.1).min(2.0)
            * mass.powf(1.0 / 6.0);
        let within = fat_kg / FAT_DENSITY / area / 0.2 + SHELL * mass.powf(1.0 / 3.0) / 0.5;
        let resistance = match medium {
            Medium::Land => 0.1 + pelt / 0.04 + within,
            Medium::Water => 0.004 + 0.1 * pelt / 0.04 + within,
        };
        let conductance = area / resistance;

        // Moving. Walking costs ~10.7·M^-0.32 J kg⁻¹ m⁻¹ (Taylor et al. 1982)
        // and scales with weight; swimming far less (water carries the body).
        // The right limbs for the medium make it cheap; crawling on the belly
        // (snails, worms) works, slowly.
        let limbs = |k: PartKind| (share(k) / 0.05).min(1.0);
        let muscle = share(PartKind::Muscle);
        let efficiency = match medium {
            Medium::Water => {
                let fins = limbs(PartKind::Fin);
                let cilia = if mass < 1e-4 {
                    limbs(PartKind::Cilia)
                } else {
                    0.0
                };
                let paddling = 0.15 * limbs(PartKind::Leg);
                fins.max(cilia).max(paddling)
            }
            Medium::Land => {
                let crawl = 0.1 * (muscle / 0.2).min(1.0);
                limbs(PartKind::Leg).max(crawl)
            }
        };
        let base_cost = match medium {
            Medium::Water => 0.6 * mass.powf(-0.3),
            Medium::Land => 10.7 * mass.powf(-0.32) * gravity,
        };
        let transport_cost = if efficiency > 0.0 {
            base_cost / efficiency
        } else {
            0.0
        };
        // Water drags at the skin with the square of the speed. What the limbs
        // waste, they waste of the push against it as well.
        let (drag, power) = match medium {
            Medium::Water => (
                0.5 * WATER_DENSITY * SKIN_DRAG * area / MUSCLE_YIELDS / efficiency.max(1e-9),
                MUSCLE_POWER * muscle * lean,
            ),
            Medium::Land => (0.0, MUSCLE_POWER * muscle * lean * efficiency),
        };

        // Eating and digesting. Bigger guts hold more and keep food longer,
        // which lets gut partners ferment fibre.
        let gut = share(PartKind::Gut);
        let gut_capacity = 6.0 * gut * lean;
        let transit = 5.0 * 3600.0 * (gut / 0.1) * lean.powf(0.25);
        let mouth = share(PartKind::Mouth);
        let filtering = g.param(PartKind::Mouth, |p| p.b);
        let bite_rate = 8e-5 * lean.powf(0.75) * (mouth / 0.02).sqrt() * (1.0 - filtering);
        let clearance = 2e-6 * lean.powf(0.75) * (mouth / 0.05).sqrt() * filtering;
        let gut_quality = 1.0 - (-gut / 0.05).exp();
        let enzymes = g.param(PartKind::Gut, |p| p.b);
        let cellulase = g.param(PartKind::Gut, |p| p.a);
        let fermentation = 1.0 - (-transit / (12.0 * 3600.0)).exp();
        let absorption = [
            0.95 * gut_quality,
            (0.65 + 0.3 * enzymes) * gut_quality,
            (0.65 + 0.3 * enzymes) * gut_quality,
            0.6 * cellulase * fermentation * gut_quality,
            0.0,
        ];

        let mut body = Physiology {
            water: Waterworks::new(g, &lean_shares, mass, area, pelt),
            lean_shares,
            mass,
            resting,
            conductance,
            transport_cost,
            drag,
            top_speed: 0.0,
            gut_capacity,
            transit,
            bite_rate,
            clearance,
            absorption,
            reach: 0.3 * mass.powf(1.0 / 3.0),
            glycogen_capacity: GLYCOGEN_PER_KG * lean,
            amino_capacity: AMINO_PER_KG * lean,
            fat_capacity: fat_gene / lean_total * lean / FAT_KG_PER_C,
            sight: SEES * (share(PartKind::Eye) * lean).cbrt(),
            smell: SMELLS * (share(PartKind::Chemoreceptor) * lean).cbrt().powi(2),
            nerves: share(PartKind::Neural) * lean / mass.powf(0.75),
            liver: LIVER * (LIVER_AT_LEAST + g.detox as f64) * resting / mass,
        };
        body.top_speed = body.speed_on(power);
        body
    }

    /// What it burns to move at `speed` m/s, W.
    pub fn moving_at(&self, speed: f64) -> f64 {
        speed * (self.transport_cost * self.mass + self.drag * speed * speed)
    }

    /// Speed that `power` W keeps it moving at, m s⁻¹ (0 if it can't move).
    pub fn speed_on(&self, power: f64) -> f64 {
        let cost = self.transport_cost * self.mass;
        if cost <= 0.0 || power <= 0.0 {
            return 0.0;
        }
        // Newton from above on a convex function: it can't overshoot.
        let mut v = power / cost;
        if self.drag > 0.0 {
            v = v.min((power / self.drag).cbrt());
            for _ in 0..8 {
                let excess = self.moving_at(v) - power;
                v -= excess / (cost + 3.0 * self.drag * v * v);
            }
        }
        v
    }

    /// How fast a body's chemistry runs at `temperature` (K), relative to its
    /// best: Q10 = 2.5 below the optimum, proteins failing above it.
    pub fn thermal_factor(g: &AnimalGenome, temperature: f64) -> f64 {
        let opt = if g.endothermy >= 0.5 {
            BODY_TEMPERATURE
        } else {
            g.temp_optimum as f64
        };
        let dt = temperature - opt;
        if dt <= 0.0 {
            2.5f64.powf(dt / 10.0)
        } else {
            (-dt / 8.0).exp()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::genome::PartGene;
    use super::*;

    #[test]
    fn warm_blooded_upkeep_follows_kleiber() {
        let g = AnimalGenome::browser();
        let p = Physiology::new(&g, 55.0, 200.0, Medium::Land, 1.0);
        // Kleiber: ~3.4·M^0.75 W for a 60 kg mammal ≈ 73 W (with repair).
        assert!((50.0..110.0).contains(&p.resting), "{}", p.resting);
        let small = Physiology::new(&g, 0.55, 2.0, Medium::Land, 1.0);
        // Per kg, small bodies burn faster.
        assert!(small.resting / 0.55 > 2.0 * p.resting / 55.0);
        // A deer's winter coat keeps it in its comfort zone well below 0 °C.
        let lower_critical = BODY_TEMPERATURE - p.resting / p.conductance;
        assert!(lower_critical < 270.0, "{lower_critical}");
        // In water it chills fast.
        let swimming = Physiology::new(&g, 55.0, 200.0, Medium::Water, 1.0);
        assert!(swimming.conductance > 5.0 * p.conductance);
    }

    #[test]
    fn cold_blooded_bodies_idle_cheaply_and_slow_in_the_cold() {
        let mut g = AnimalGenome::browser();
        g.endothermy = 0.0;
        g.temp_optimum = 300.0;
        let reptile = Physiology::new(&g, 55.0, 200.0, Medium::Land, 1.0);
        let mammal = Physiology::new(&AnimalGenome::browser(), 55.0, 200.0, Medium::Land, 1.0);
        assert!(reptile.resting < 0.2 * mammal.resting);
        assert!(Physiology::thermal_factor(&g, 280.0) < 0.2);
        assert!(Physiology::thermal_factor(&g, 310.0) < 0.3);
        // A snail burns ~10–30 mW.
        let snail = Physiology::new(&AnimalGenome::grazer(), 0.018, 0.1, Medium::Land, 1.0);
        assert!((0.005..0.04).contains(&snail.resting), "{}", snail.resting);
    }

    #[test]
    fn legs_walk_fins_swim_and_guts_ferment() {
        let deer = Physiology::new(&AnimalGenome::browser(), 55.0, 200.0, Medium::Land, 1.0);
        assert!((1.0..10.0).contains(&deer.top_speed), "{}", deer.top_speed);
        let snail = Physiology::new(&AnimalGenome::grazer(), 0.018, 0.1, Medium::Land, 1.0);
        assert!(
            snail.top_speed < 0.02 && snail.top_speed > 0.0005,
            "{}",
            snail.top_speed
        );
        // It swims about as fast as a person runs out of breath swimming; an
        // otter's webbed feet make it as fast at a tenth of the weight.
        let swims = Physiology::new(&AnimalGenome::browser(), 55.0, 200.0, Medium::Water, 1.0);
        assert!((1.0..2.0).contains(&swims.top_speed), "{}", swims.top_speed);
        let mut otter = AnimalGenome::browser();
        otter.parts.push(PartGene {
            kind: PartKind::Fin,
            weight: 0.04,
            a: 0.0,
            b: 0.0,
        });
        let otter = Physiology::new(&otter, 7.0, 25.0, Medium::Water, 1.0);
        assert!((1.5..3.0).contains(&otter.top_speed), "{}", otter.top_speed);
        // Heavier worlds make walking dearer.
        let heavy = Physiology::new(&AnimalGenome::browser(), 55.0, 200.0, Medium::Land, 2.0);
        assert!((heavy.transport_cost / deer.transport_cost - 2.0).abs() < 1e-9);
        // A snail can't swim.
        let sunk = Physiology::new(&AnimalGenome::grazer(), 0.018, 0.1, Medium::Water, 1.0);
        assert_eq!(sunk.top_speed, 0.0);
        // Fibre needs gut partners and time.
        assert!(deer.absorption[FIBRE] > 0.3);
        assert!(snail.absorption[FIBRE] < deer.absorption[FIBRE]);
        // A deer's gut holds a day's food or so.
        let per_day = deer.gut_capacity / deer.transit * 86_400.0;
        assert!((30.0..120.0).contains(&per_day), "{per_day}");
    }

    #[test]
    fn food_composition_carries_its_nitrogen() {
        for kind in FoodKind::ALL {
            for n_per_c in [0.0, 0.01, 0.04, 0.15] {
                let c = kind.composition(n_per_c);
                assert!((c.iter().sum::<f64>() - 1.0).abs() < 1e-12);
                assert!((c[PROTEIN] / PROTEIN_C_PER_N - n_per_c).abs() < 1e-12);
            }
        }
    }
}
