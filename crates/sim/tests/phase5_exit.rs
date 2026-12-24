//! Phase 5 exit checks (design §8, §13): animals with brains find more food
//! than chance would give them, learn within their lives which plant makes them
//! sick, and gather at water when the land dries out; their books balance and
//! runs replay exactly.

use dirtbox_core::{Rng, SimTime};
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_organism::animal::brain::BrainGene;
use dirtbox_organism::animal::surface::{Flat, Stand, nearest, rivers, stand};
use dirtbox_organism::animal::{Animal, AnimalGenome, AnimalParams, Animals, PartKind};
use dirtbox_sim::World;
use dirtbox_sim::nursery::{ground, trial};

const DAY: f64 = 86_400.0;

fn days(d: f64) -> SimTime {
    SimTime::from_seconds_ceil(d * DAY)
}

/// Animals that live as they are, without mutants.
fn visitors() -> Animals {
    let params = AnimalParams {
        mutation_rate: 0.0,
        structural_rate: 0.0,
        ..AnimalParams::default()
    };
    Animals::new(params, 5)
}

/// Land between these temperatures (K) with more than so many leaves within a
/// metre of the ground, mol C m⁻².
fn green(w: &World, warm: std::ops::Range<f64>, leaves: f64) -> Vec<CellId> {
    let s = w.state();
    s.grid
        .cells()
        .filter(|&c| {
            !s.terrain.is_ocean(c)
                && warm.contains(&s.climate.temperature[c as usize])
                && s.vegetation.reachable_leaves(c, 1.0) > leaves
        })
        .collect()
}

/// Brains raised in the nursery do better in a world that none of them has ever
/// seen than bodies that wander and eat what they find, and than brains wired
/// at random.
#[test]
fn brains_find_food_better_than_chance() {
    let mut w = ground(4_242, &PlantGenome::modern(), 2.0).unwrap();
    let homes = green(&w, 280.0..306.0, 0.02);
    for (name, brainy, body) in [
        ("deer", AnimalGenome::deer(), AnimalGenome::browser()),
        ("snail", AnimalGenome::snail(), AnimalGenome::grazer()),
    ] {
        let mut genomes = vec![brainy, body.clone()];
        let mut rng = Rng::from_seed(1);
        genomes.extend((0..12).map(|_| AnimalGenome {
            brain: BrainGene::random(&mut rng, 8),
            ..body.clone()
        }));
        let runs = trial(&mut w, &homes, &genomes, 60, 3.0, 9);
        let mut random: Vec<f64> = runs[2..].iter().map(|r| r.0).collect();
        random.sort_by(f64::total_cmp);
        eprintln!(
            "{name}: energy won in 3 days, in days of upkeep: raised {:.2}, brainless {:.2}, \
             random brains {:.2} at best and {:.2} in the middle",
            runs[0].0,
            runs[1].0,
            random[random.len() - 1],
            random[random.len() / 2],
        );
        assert!(runs[0].1 > 0.95, "{name}: only {:.2} lived", runs[0].1);
        assert!(runs[0].0 > runs[1].0 + 0.3, "{name}: no better than none");
        assert!(runs[0].0 > random[random.len() - 1], "{name}: only luck");
    }
}

/// Two grasses that differ in scent alone, one of them poisonous: deer eat both
/// at first, and less and less of the bad one, whichever of the two it is. The
/// same brains without learning go on as they began.
#[test]
fn they_learn_to_leave_the_plant_that_sickens_them() {
    let deer = AnimalGenome::deer();
    let mut fixed = deer.clone();
    for s in &mut fixed.brain.synapses {
        s.learning = 0.0;
    }
    for bad in [0, 1] {
        let grass = |k: usize, scent: f32| PlantGenome {
            scent: [scent, 0.0],
            toxin: if k == bad { 0.9 } else { 0.0 },
            ..PlantGenome::savanna_grass()
        };
        let mut w = ground(77, &[grass(0, -0.8), grass(1, 0.8)], 2.0).unwrap();
        let homes = green(&w, 286.0..303.0, 0.5);
        let mut shares = Vec::new();
        for g in [&deer, &fixed] {
            let mut animals = visitors();
            let s = w.state_mut();
            s.release(&mut animals, &homes, g.clone(), 80, SimTime::ZERO);
            // Share of the bad plant among the leaves eaten each day.
            let mut before = (0.0, 0.0);
            let daily: Vec<f64> = (1..=6)
                .map(|d| {
                    s.step_apart(&mut animals, days(d as f64));
                    let t = animals.totals();
                    let now = (t.poison / 0.9, t.eaten[0]);
                    let share = (now.0 - before.0) / (now.1 - before.1);
                    before = now;
                    share
                })
                .collect();
            let sick =
                animals.animals().iter().map(Animal::sickness).sum::<f64>() / animals.len() as f64;
            eprintln!(
                "plant {bad} is poisonous, {}: {} of the leaves eaten, day by day; {sick:.2} sick",
                if shares.is_empty() {
                    "learning"
                } else {
                    "fixed"
                },
                daily
                    .iter()
                    .map(|s| format!("{:.0}%", s * 100.0))
                    .collect::<Vec<_>>()
                    .join(" "),
            );
            shares.push((daily, sick));
        }
        let (learns, fixed) = (&shares[0], &shares[1]);
        assert!(learns.0[5] < 0.7 * learns.0[0], "they learnt too little");
        assert!(
            learns.0[5] < 0.7 * fixed.0[5],
            "learning made no difference"
        );
        assert!(learns.1 < fixed.1, "it did not spare them the sickness");
    }
}
