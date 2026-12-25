//! Phase 5 exit checks (design §8, §13): animals with brains find more food
//! than chance would give them, learn within their lives which plant makes them
//! sick, and leave land that dries out; their books balance and runs replay
//! exactly.

use std::collections::HashMap;

use dirtbox_chemistry::moles_per_bar;
use dirtbox_core::{Rng, SimTime};
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_organism::animal::brain::BrainGene;
use dirtbox_organism::animal::{Animal, AnimalGenome, AnimalParams, Animals};
use dirtbox_sim::World;
use dirtbox_sim::nursery::{ground, homes, trial};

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

/// In its dry season grassland withers, and with it the water in its leaves.
/// Deer with brains then leave it for land that is still green, and keep their
/// water, while those on green land stay where they are. Bodies without a brain
/// stay in the drought and dry out.
#[test]
fn drought_drives_them_to_greener_land() {
    let mut w = ground(909, &[PlantGenome::savanna_grass()], 2.0).unwrap();
    let parched = homes(&w, true);
    let lush: Vec<CellId> = {
        let v = &w.state().vegetation;
        let green = |c: &CellId| {
            let [green, withered] = v.fodder(*c, 1.0);
            green > 0.5 && withered < 0.1 * green
        };
        homes(&w, false).into_iter().filter(green).collect()
    };
    let mut fares = |cells: &[CellId], g: &AnimalGenome| {
        let mut animals = visitors();
        w.state_mut()
            .release(&mut animals, cells, g.clone(), 80, SimTime::ZERO);
        let home: HashMap<u64, CellId> = animals
            .animals()
            .iter()
            .map(|a| (a.serial, a.cell))
            .collect();
        w.state_mut().step_apart(&mut animals, days(4.0));
        let n = animals.len() as f64;
        let away = |a: &&Animal| !cells.contains(&a.cell);
        let left = animals.animals().iter().filter(away).count() as f64 / n;
        let moved = |a: &&Animal| home.get(&a.serial) != Some(&a.cell);
        let moved = animals.animals().iter().filter(moved).count() as f64 / n;
        let water = animals.animals().iter().map(|a| a.water_left(g));
        let water = water.sum::<f64>() / n;
        (left, moved, water)
    };
    let (deer, body) = (AnimalGenome::deer(), AnimalGenome::browser());
    let mut runs = Vec::new();
    for (land, name, cells, g) in [
        ("parched", "deer", &parched, &deer),
        ("parched", "brainless", &parched, &body),
        ("green", "deer", &lush, &deer),
    ] {
        let run = fares(cells, g);
        eprintln!(
            "{name} from {land} land ({} cells), after 4 days: {:.0}% have left such land, \
             {:.0}% their own cell, {:.0}% of their water left",
            cells.len(),
            run.0 * 100.0,
            run.1 * 100.0,
            run.2 * 100.0,
        );
        runs.push(run);
    }
    let [dry, brainless, green] = runs[..] else {
        unreachable!()
    };
    assert!(dry.0 > 0.5, "they stayed in the drought");
    assert!(dry.0 > 3.0 * brainless.0, "they left by chance");
    assert!(dry.1 > 1.5 * green.1, "they would have left anyway");
    assert!(dry.2 > brainless.2 + 0.1, "it did them no good");
}

fn carbon(w: &World) -> f64 {
    let s = w.state();
    let a = &s.planet().atmosphere;
    let geo = s.climate.geometry();
    (a.co2 + a.ch4) * moles_per_bar(s.planet())
        + s.sea_carbon.carbon
        + s.life.carbon_inventory(geo)
        + s.vegetation.carbon_inventory(geo)
        + s.animals.carbon_inventory()
}

/// Thinking, choosing and falling sick leave the books in order, and the same
/// seed gives the same lives.
#[test]
fn minds_replay_exactly_and_the_books_balance() {
    let run = || {
        let bad = PlantGenome {
            toxin: 0.9,
            ..PlantGenome::grass()
        };
        let mut w = ground(33, &[bad, PlantGenome::savanna_grass()], 1.0).unwrap();
        w.set_season_speed(1.0).unwrap();
        let homes = green(&w, 283.0..303.0, 0.2);
        w.introduce_animals(&homes, AnimalGenome::deer(), 30);
        w.introduce_animals(&homes, AnimalGenome::snail(), 30);
        let before = carbon(&w);
        let end = w.state().now().seconds() + 5.0 * DAY;
        w.run_until(SimTime::from_seconds_ceil(end));
        let drift = (carbon(&w) - before) / before;
        assert!(drift.abs() < 1e-9, "carbon drifted by {drift:e}");
        let animals = &w.state().animals;
        assert!(animals.totals().poison > 0.0, "nothing poisonous was eaten");
        for a in animals.animals() {
            let l = &a.ledger;
            let (came, left) = (
                l.inherited + l.absorbed,
                a.energy() + l.spent() + l.offspring,
            );
            assert!(
                (came - left).abs() <= 1e-9 * came,
                "{came} J in, {left} out"
            );
        }
        (w.state_hash(), animals.len())
    };
    let (first, second) = std::thread::scope(|s| {
        let other = s.spawn(run);
        (run(), other.join().unwrap())
    });
    assert!(first.1 > 0);
    assert_eq!(first, second);
}
