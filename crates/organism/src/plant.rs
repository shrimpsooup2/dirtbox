//! Producer genomes: how a multicellular photosynthesiser builds itself
//! (design §7.2, §7.6). Plants, mosses and seaweeds are all this one model
//! with different settings.

use dirtbox_chemistry::{Genome, Module};
use dirtbox_core::Rng;
use dirtbox_planet::stars::OXYGENIC_RED_LIMIT_NM;

#[derive(Clone, Debug, PartialEq)]
pub struct PlantGenome {
    /// Height the plant grows to, m. Crusts are millimetres; trees tens of metres.
    pub max_height: f32,
    /// How new growth is split between leaves, roots and wood (relative weights).
    pub leaf_share: f32,
    pub root_share: f32,
    pub wood_share: f32,
    /// Share of a mature plant's surplus spent on seeds (or spores), 0–1.
    pub seed_share: f32,
    /// Carbon per seed, mol C. Small seeds are many and travel far; big seeds
    /// survive in the shade.
    pub seed_mass: f32,
    /// Share of seeds that leave the cell (wind, water), 0–1.
    pub dispersal: f32,
    /// 0 = evergreen, 1 = drops its leaves in bad seasons.
    pub deciduous: f32,
    /// Optimal temperature, K, and the width of the comfortable range, K.
    pub temp_optimum: f32,
    pub temp_tolerance: f32,
    /// How far below freezing its tissues survive, K.
    pub frost_hardiness: f32,
    /// 0–1: how hard its vessels and leaves can pull on water before they
    /// fail (see [`crate::water::breaking_tension`]). Tough tissue grows slower
    /// at best, and its wood is denser.
    pub drought_tolerance: f32,
    /// 0–1: hosts nitrogen-fixing partners in its roots (costs sugar).
    pub nitrogen_fixing: f32,
    /// 0 = aquatic, 1 = fully adapted to land (cuticle, roots, vessels).
    pub land: f32,
    /// Centre of the leaf pigments' absorption, nm: they catch light in two
    /// peaks either side of it and reflect the rest (Earth's plants: 550 nm,
    /// absorbing blue and red and looking green).
    pub pigment: f32,
    /// Depth above which 95% of the roots lie, m. Deep roots reach water that
    /// others can't, but cost more and find fewer nutrients.
    pub root_depth: f32,
    /// Water stored in fleshy leaves and stems, kg per m² of leaf. The tissue
    /// that holds it costs carbon.
    pub succulence: f32,
    /// 0–1: how much of its CO₂ it concentrates before use (C4). This saves
    /// water and stops the waste that heat brings, but costs energy.
    pub concentrates: f32,
    /// 0–1: how much of its CO₂ it takes in at night (CAM), when the air is
    /// moist. It can hold only as much as its water stores have room for.
    pub night_breathing: f32,
    /// 0–1: air channels that let roots breathe in waterlogged ground. They
    /// cost upkeep, and such roots draw less water from dry soil.
    pub air_channels: f32,
    /// Salt in the water that it can live with, g/kg. Keeping salt out costs
    /// upkeep, whether there is any or not.
    pub salt_tolerance: f32,
    /// 0–1: how well its seeds float. Water carries them far, but the float
    /// takes the place of food for the seedling.
    pub buoyancy: f32,
    /// 0–1: poisons in its leaves, which sicken what eats them unless its liver
    /// can take them apart. Making them costs carbon.
    pub toxin: f32,
    /// What its leaves smell and taste of, −1 to 1 on two scales. It means
    /// nothing by itself, but animals can learn what it goes with.
    pub scent: [f32; 2],
}

/// A kind of plant to sow: its name, and what grows its genome.
pub type Kind = (&'static str, fn() -> PlantGenome);

/// The kinds of plants that can be sown by hand.
pub const KINDS: [Kind; 11] = [
    ("moss", PlantGenome::moss),
    ("grass", PlantGenome::grass),
    ("savanna grass", PlantGenome::savanna_grass),
    ("tree", PlantGenome::tree),
    ("conifer", PlantGenome::conifer),
    ("acacia", PlantGenome::acacia),
    ("olive", PlantGenome::olive),
    ("reed", PlantGenome::reed),
    ("mangrove", PlantGenome::mangrove),
    ("saltwort", PlantGenome::saltwort),
    ("cactus", PlantGenome::cactus),
];

/// Largest values of the genes that aren't shares.
const DEEPEST_ROOTS: f32 = 40.0;
const FLESHIEST: f32 = 20.0;
const SALTIEST: f32 = 150.0;

impl PlantGenome {
    /// The first multicellular producer, built from a colony-forming
    /// photosynthetic strain: a thin mat or filament in the water (or a crust
    /// on land), spreading by spores.
    pub fn from_strain(g: &Genome, on_land: bool) -> Self {
        PlantGenome {
            max_height: 0.02,
            leaf_share: 0.7,
            root_share: 0.2,
            wood_share: 0.1,
            seed_share: 0.3,
            seed_mass: 1e-7,
            dispersal: 0.5,
            deciduous: 0.0,
            temp_optimum: g.temp_optimum,
            temp_tolerance: g.temp_tolerance.max(8.0),
            frost_hardiness: 2.0,
            drought_tolerance: (0.3 * g.dormancy).min(1.0),
            nitrogen_fixing: (g.efficiency(Module::NitrogenFixation) as f32 * g.differentiation)
                .min(1.0),
            land: if on_land { 0.3 } else { 0.0 },
            pigment: g.pigment.min(OXYGENIC_RED_LIMIT_NM as f32 - 50.0),
            root_depth: 0.02,
            succulence: 0.0,
            concentrates: 0.0,
            night_breathing: 0.0,
            air_channels: 0.0,
            salt_tolerance: g.salinity.clamp(0.0, SALTIEST),
            buoyancy: 0.0,
            toxin: 0.0,
            scent: [0.0, 0.0],
        }
    }

    /// A moss-like ground cover (for seeding and tests).
    pub fn moss() -> Self {
        PlantGenome {
            max_height: 0.03,
            leaf_share: 0.7,
            root_share: 0.25,
            wood_share: 0.05,
            seed_share: 0.3,
            seed_mass: 1e-7,
            dispersal: 0.6,
            deciduous: 0.0,
            temp_optimum: 285.0,
            temp_tolerance: 12.0,
            frost_hardiness: 25.0,
            drought_tolerance: 0.6,
            // Cyanobacterial partners, as in lichens and moss crusts.
            nitrogen_fixing: 0.4,
            land: 0.9,
            pigment: 550.0,
            root_depth: 0.05,
            succulence: 0.0,
            concentrates: 0.0,
            night_breathing: 0.0,
            air_channels: 0.0,
            salt_tolerance: 2.0,
            buoyancy: 0.0,
            toxin: 0.0,
            scent: [-0.4, -0.6],
        }
    }

    /// A grass-like herb.
    pub fn grass() -> Self {
        PlantGenome {
            max_height: 0.5,
            leaf_share: 0.55,
            root_share: 0.4,
            wood_share: 0.05,
            seed_share: 0.25,
            seed_mass: 2e-4,
            dispersal: 0.3,
            deciduous: 0.8,
            temp_optimum: 295.0,
            temp_tolerance: 10.0,
            frost_hardiness: 15.0,
            drought_tolerance: 0.5,
            nitrogen_fixing: 0.0,
            land: 1.0,
            pigment: 550.0,
            root_depth: 0.6,
            succulence: 0.0,
            concentrates: 0.0,
            night_breathing: 0.0,
            air_channels: 0.0,
            salt_tolerance: 2.0,
            buoyancy: 0.0,
            toxin: 0.0,
            scent: [0.1, -0.8],
        }
    }

    /// A broadleaf tree.
    pub fn tree() -> Self {
        PlantGenome {
            max_height: 25.0,
            leaf_share: 0.3,
            root_share: 0.25,
            wood_share: 0.45,
            seed_share: 0.1,
            seed_mass: 0.02,
            dispersal: 0.15,
            deciduous: 0.2,
            temp_optimum: 297.0,
            temp_tolerance: 9.0,
            frost_hardiness: 10.0,
            drought_tolerance: 0.2,
            nitrogen_fixing: 0.0,
            land: 1.0,
            pigment: 550.0,
            root_depth: 2.5,
            succulence: 0.0,
            concentrates: 0.0,
            night_breathing: 0.0,
            air_channels: 0.0,
            salt_tolerance: 2.0,
            buoyancy: 0.0,
            toxin: 0.1,
            scent: [-0.5, 0.4],
        }
    }

    /// A grass of hot, bright country, which concentrates its CO₂. In the dry
    /// season all of it above the ground dies back and stands as straw.
    pub fn savanna_grass() -> Self {
        PlantGenome {
            max_height: 1.0,
            deciduous: 1.0,
            temp_optimum: 300.0,
            frost_hardiness: 5.0,
            root_depth: 0.8,
            concentrates: 1.0,
            toxin: 0.0,
            scent: [0.3, -0.7],
            ..Self::grass()
        }
    }

    /// A conifer of cold forests: evergreen needles that stand hard frost.
    pub fn conifer() -> Self {
        PlantGenome {
            max_height: 22.0,
            seed_mass: 5e-3,
            temp_optimum: 287.0,
            temp_tolerance: 10.0,
            frost_hardiness: 45.0,
            deciduous: 0.0,
            drought_tolerance: 0.4,
            root_depth: 1.2,
            toxin: 0.3,
            scent: [-0.9, 0.8],
            ..Self::tree()
        }
    }

    /// A thorn tree of dry woodland and savanna: deep roots, tough vessels and
    /// leaves that it sheds in the dry season.
    pub fn acacia() -> Self {
        PlantGenome {
            max_height: 10.0,
            seed_mass: 0.01,
            temp_optimum: 300.0,
            frost_hardiness: 5.0,
            deciduous: 0.8,
            drought_tolerance: 0.6,
            nitrogen_fixing: 0.3,
            root_depth: 4.0,
            toxin: 0.2,
            scent: [0.5, 0.3],
            ..Self::tree()
        }
    }

    /// An olive-like tree of dry country with some rain in every season or a
    /// mild wet winter: small, tough evergreen leaves.
    pub fn olive() -> Self {
        PlantGenome {
            max_height: 12.0,
            seed_mass: 0.01,
            temp_optimum: 296.0,
            temp_tolerance: 10.0,
            frost_hardiness: 10.0,
            deciduous: 0.0,
            drought_tolerance: 0.7,
            root_depth: 2.5,
            toxin: 0.3,
            scent: [-0.2, 0.9],
            ..Self::tree()
        }
    }

    /// A reed of marshes and lake shores.
    pub fn reed() -> Self {
        PlantGenome {
            max_height: 2.5,
            wood_share: 0.2,
            seed_mass: 5e-5,
            drought_tolerance: 0.2,
            root_depth: 0.5,
            air_channels: 0.9,
            salt_tolerance: 8.0,
            buoyancy: 0.6,
            toxin: 0.0,
            scent: [-0.1, -0.4],
            ..Self::grass()
        }
    }

    /// A mangrove: a tree of warm tidal shores.
    pub fn mangrove() -> Self {
        PlantGenome {
            max_height: 12.0,
            seed_mass: 0.03,
            temp_optimum: 299.0,
            frost_hardiness: 1.0,
            drought_tolerance: 0.6,
            root_depth: 0.6,
            air_channels: 0.9,
            salt_tolerance: 45.0,
            buoyancy: 0.9,
            deciduous: 0.0,
            toxin: 0.3,
            scent: [0.7, 0.6],
            ..Self::tree()
        }
    }

    /// A saltwort: a small fleshy herb of salt marshes and salt-lake shores.
    pub fn saltwort() -> Self {
        PlantGenome {
            max_height: 0.3,
            seed_mass: 2e-5,
            drought_tolerance: 0.9,
            root_depth: 0.3,
            succulence: 1.0,
            air_channels: 0.6,
            salt_tolerance: 80.0,
            buoyancy: 0.5,
            toxin: 0.1,
            scent: [0.9, -0.2],
            ..Self::grass()
        }
    }

    /// A cactus-like plant of seasonal deserts.
    pub fn cactus() -> Self {
        PlantGenome {
            max_height: 2.0,
            leaf_share: 0.5,
            root_share: 0.2,
            wood_share: 0.3,
            seed_mass: 1e-4,
            deciduous: 0.0,
            temp_optimum: 299.0,
            temp_tolerance: 11.0,
            frost_hardiness: 5.0,
            drought_tolerance: 0.6,
            root_depth: 0.3,
            succulence: 8.0,
            night_breathing: 1.0,
            toxin: 0.1,
            scent: [0.8, 0.1],
            ..Self::grass()
        }
    }

    /// Kinds of plants that cover today's Earth between them.
    pub fn modern() -> Vec<Self> {
        KINDS.iter().map(|(_, plant)| plant()).collect()
    }

    /// The kind of plant with this name in [`KINDS`].
    pub fn named(name: &str) -> Option<Self> {
        KINDS
            .iter()
            .find(|(kind, _)| *kind == name)
            .map(|(_, plant)| plant())
    }

    /// Shares of its photosynthesis that run the common way (C3), concentrate
    /// CO₂ (C4) and take it in at night (CAM); they sum to 1.
    pub fn pathways(&self) -> [f64; 3] {
        let (c4, cam) = (self.concentrates as f64, self.night_breathing as f64);
        let special = c4 + cam;
        if special > 1.0 {
            [0.0, c4 / special, cam / special]
        } else {
            [1.0 - special, c4, cam]
        }
    }

    /// Shares of the fine roots in topsoil `top` m thick and in the soil below
    /// it, down to `bottom` m. Roots thin out exponentially with depth
    /// (Jackson et al. 1996).
    pub fn root_layers(&self, top: f64, bottom: f64) -> [f64; 2] {
        // e^(−3) = 5% lie below `root_depth`.
        let below = |z: f64| (-3.0 * z / self.root_depth.max(1e-3) as f64).exp();
        let under = if bottom > top {
            below(top) - below(bottom)
        } else {
            0.0
        };
        [1.0 - below(top), under]
    }

    /// Allocation weights normalised to sum to 1: (leaf, root, wood).
    pub fn allocation(&self) -> (f64, f64, f64) {
        let (l, r, w) = (
            self.leaf_share as f64,
            self.root_share as f64,
            self.wood_share as f64,
        );
        let t = (l + r + w).max(1e-9);
        (l / t, r / t, w / t)
    }

    /// How different two genomes are (0 = identical).
    pub fn distance(&self, o: &PlantGenome) -> f64 {
        let ln = |a: f32, b: f32| ((a.max(1e-9) / b.max(1e-9)) as f64).ln().abs();
        ln(self.max_height, o.max_height)
            + 0.3 * ln(self.seed_mass, o.seed_mass)
            + ((self.leaf_share - o.leaf_share).abs()
                + (self.root_share - o.root_share).abs()
                + (self.wood_share - o.wood_share).abs()
                + (self.seed_share - o.seed_share).abs()
                + (self.dispersal - o.dispersal).abs()
                + (self.deciduous - o.deciduous).abs()
                + (self.drought_tolerance - o.drought_tolerance).abs()
                + (self.nitrogen_fixing - o.nitrogen_fixing).abs()
                + (self.concentrates - o.concentrates).abs()
                + (self.night_breathing - o.night_breathing).abs()
                + (self.air_channels - o.air_channels).abs()
                + 0.5 * (self.buoyancy - o.buoyancy).abs()
                + (self.toxin - o.toxin).abs()
                + 0.3 * (self.scent[0] - o.scent[0]).abs()
                + 0.3 * (self.scent[1] - o.scent[1]).abs()
                + 2.0 * (self.land - o.land).abs()) as f64
            + 0.3 * ln(self.root_depth, o.root_depth)
            + 0.5 * ln(self.succulence + 0.3, o.succulence + 0.3)
            + 0.5 * ln(self.salt_tolerance + 5.0, o.salt_tolerance + 5.0)
            + ((self.temp_optimum - o.temp_optimum).abs() / 10.0) as f64
            + ((self.temp_tolerance - o.temp_tolerance).abs() / 10.0) as f64
            + ((self.frost_hardiness - o.frost_hardiness).abs() / 10.0) as f64
            + ((self.pigment - o.pigment).abs() / 50.0) as f64
    }

    /// A copy with one or two genes nudged.
    pub fn mutant(&self, rng: &mut Rng) -> PlantGenome {
        let mut g = self.clone();
        let changes = 1 + rng.below(2);
        for _ in 0..changes {
            let n = |rng: &mut Rng, sd: f64| (rng.normal() * sd) as f32;
            let unit = |v: f32, rng: &mut Rng| (v + n(rng, 0.06)).clamp(0.0, 1.0);
            let logn =
                |v: f32, rng: &mut Rng, sd: f64| (v as f64 * (rng.normal() * sd).exp()) as f32;
            // Grows or shrinks by a share of itself, and can start from nothing.
            let from_nothing = |v: f32, floor: f32, rng: &mut Rng| {
                ((v + floor) as f64 * (rng.normal() * 0.35).exp()) as f32 - floor
            };
            match rng.below(23) {
                0 | 1 => g.max_height = logn(g.max_height, rng, 0.25).clamp(0.003, 120.0),
                2 => g.leaf_share = unit(g.leaf_share, rng).max(0.02),
                3 => g.root_share = unit(g.root_share, rng).max(0.02),
                4 => g.wood_share = unit(g.wood_share, rng),
                5 => g.seed_share = unit(g.seed_share, rng).clamp(0.01, 0.9),
                6 => g.seed_mass = logn(g.seed_mass, rng, 0.5).clamp(1e-8, 0.5),
                7 => g.dispersal = unit(g.dispersal, rng),
                8 => g.deciduous = unit(g.deciduous, rng),
                9 => {
                    if rng.chance(0.5) {
                        g.temp_optimum = (g.temp_optimum + n(rng, 2.0)).clamp(250.0, 330.0);
                    } else {
                        g.temp_tolerance = (g.temp_tolerance + n(rng, 1.0)).clamp(3.0, 25.0);
                    }
                }
                10 => g.frost_hardiness = (g.frost_hardiness + n(rng, 3.0)).clamp(0.0, 70.0),
                12 => g.pigment = (g.pigment + n(rng, 12.0)).clamp(350.0, 720.0),
                11 => {
                    if rng.chance(0.5) {
                        g.drought_tolerance = unit(g.drought_tolerance, rng);
                    } else {
                        g.nitrogen_fixing = unit(g.nitrogen_fixing, rng);
                    }
                }
                13 => g.land = unit(g.land, rng),
                14 => {
                    g.root_depth = logn(g.root_depth, rng, 0.35).clamp(0.005, DEEPEST_ROOTS);
                }
                15 => g.succulence = from_nothing(g.succulence, 0.3, rng).clamp(0.0, FLESHIEST),
                16 => g.concentrates = (g.concentrates + n(rng, 0.15)).clamp(0.0, 1.0),
                17 => g.night_breathing = (g.night_breathing + n(rng, 0.15)).clamp(0.0, 1.0),
                18 => g.air_channels = (g.air_channels + n(rng, 0.12)).clamp(0.0, 1.0),
                19 => {
                    g.salt_tolerance =
                        from_nothing(g.salt_tolerance, 4.0, rng).clamp(0.0, SALTIEST);
                }
                20 => g.buoyancy = (g.buoyancy + n(rng, 0.12)).clamp(0.0, 1.0),
                21 => g.toxin = (g.toxin + n(rng, 0.1)).clamp(0.0, 1.0),
                _ => {
                    let k = rng.below(2) as usize;
                    g.scent[k] = (g.scent[k] + n(rng, 0.2)).clamp(-1.0, 1.0);
                }
            }
        }
        g
    }

    /// Everyday name for the growth form.
    pub fn form(&self) -> GrowthForm {
        let height = self.max_height;
        let woody = self.allocation().2 >= 0.25;
        if self.land < 0.5 {
            GrowthForm::Seaweed
        } else if height < 0.05 {
            GrowthForm::Crust
        } else if self.succulence >= 2.0 {
            GrowthForm::Succulent
        } else if self.air_channels >= 0.5 && woody && self.salt_tolerance >= 15.0 {
            GrowthForm::Mangrove
        } else if self.air_channels >= 0.5 && !woody && height < 6.0 {
            GrowthForm::Reed
        } else if height < 1.5 {
            GrowthForm::Herb
        } else if height < 6.0 {
            GrowthForm::Shrub
        } else {
            GrowthForm::Tree
        }
    }
}

/// Broad growth forms, by height, habitat and dealings with water.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GrowthForm {
    Seaweed,
    Crust,
    Herb,
    Shrub,
    Tree,
    Reed,
    Mangrove,
    Succulent,
}

/// Number of [`GrowthForm`]s.
pub const FORMS: usize = GrowthForm::ALL.len();

impl GrowthForm {
    pub const ALL: [GrowthForm; 8] = [
        GrowthForm::Seaweed,
        GrowthForm::Crust,
        GrowthForm::Herb,
        GrowthForm::Shrub,
        GrowthForm::Tree,
        GrowthForm::Reed,
        GrowthForm::Mangrove,
        GrowthForm::Succulent,
    ];

    pub fn label(self) -> &'static str {
        match self {
            GrowthForm::Seaweed => "Seaweeds and water plants",
            GrowthForm::Crust => "Mosses and crusts",
            GrowthForm::Herb => "Herbs and grasses",
            GrowthForm::Shrub => "Shrubs",
            GrowthForm::Tree => "Trees",
            GrowthForm::Reed => "Reeds and rushes",
            GrowthForm::Mangrove => "Mangroves",
            GrowthForm::Succulent => "Succulents",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mutants_stay_in_bounds() {
        let mut rng = Rng::from_seed(9);
        let mut g = PlantGenome::grass();
        for _ in 0..5000 {
            g = g.mutant(&mut rng);
            assert!((0.003..=120.0).contains(&g.max_height));
            assert!((1e-8..=0.5).contains(&g.seed_mass));
            let (l, r, w) = g.allocation();
            assert!((l + r + w - 1.0).abs() < 1e-9 && l > 0.0);
            assert!((0.0..=1.0).contains(&g.land));
            assert!((0.005..=DEEPEST_ROOTS).contains(&g.root_depth));
            assert!((0.0..=FLESHIEST).contains(&g.succulence));
            assert!((0.0..=SALTIEST).contains(&g.salt_tolerance));
            assert!((g.pathways().iter().sum::<f64>() - 1.0).abs() < 1e-9);
        }
        assert!(g.distance(&PlantGenome::grass()) > 0.0);
        assert_eq!(g.distance(&g), 0.0);
    }

    #[test]
    fn graduated_producers_start_small_and_aquatic() {
        let mut s = Genome::base_bacterium();
        s.modules[Module::OxygenicPhotosynthesis.index()] = 0.6;
        let p = PlantGenome::from_strain(&s, false);
        assert_eq!(p.form(), GrowthForm::Seaweed);
        assert!(p.max_height < 0.1);
        assert_eq!(PlantGenome::tree().form(), GrowthForm::Tree);
        assert_eq!(PlantGenome::moss().form(), GrowthForm::Crust);
        assert_eq!(PlantGenome::reed().form(), GrowthForm::Reed);
        assert_eq!(PlantGenome::mangrove().form(), GrowthForm::Mangrove);
        assert_eq!(PlantGenome::cactus().form(), GrowthForm::Succulent);
    }
}
