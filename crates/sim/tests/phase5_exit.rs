//! Phase 5 exit checks (design §8, §13): animals with brains find more food
//! than chance would give them, learn within their lives which plant makes them
//! sick, and gather at water when the land dries out; their books balance and
//! runs replay exactly.

use dirtbox_chemistry::moles_per_bar;
use dirtbox_core::{Rng, SimTime};
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_organism::animal::brain::BrainGene;
use dirtbox_organism::animal::surface::{Flat, nearest, rivers};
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

/// Whether an animal is in water, or as close to an open river as it would
/// have to be to drink from it soon.
fn by_water(w: &World, radius: f64, a: &Animal) -> bool {
    let s = w.state();
    if a.ford.is_some() || a.bank.is_some() {
        return true;
    }
    let flat = Flat::around(&s.grid, a.cell, radius);
    let lines = rivers(&s.grid, &s.terrain, &s.climate, &flat, a.cell, 0.0);
    nearest(lines, flat.of(a.position)).is_some_and(|(away, ..)| away < 50.0)
}

/// Where the land has dried out, thirst leads deer to the rivers; where leaves
/// are wet with rain, they have no reason to go there. Bodies without a brain
/// come upon rivers by chance alone, in either.
#[test]
fn thirst_leads_them_to_water() {
    let plants = [PlantGenome::savanna_grass(), PlantGenome::acacia()];
    let mut w = ground(909, &plants, 2.0).unwrap();
    let river = |w: &World, c: CellId| w.state().climate.land.river(c as usize).width > 1.0;
    let rain = |w: &World, c: CellId| w.state().climate.precipitation[c as usize] * DAY;
    let mut dry = homes(&w, true);
    dry.retain(|&c| river(&w, c));
    let mut wet = homes(&w, false);
    wet.retain(|&c| river(&w, c) && rain(&w, c) > 3.0);
    let mut stays = |cells: &[CellId], g: &AnimalGenome| {
        let mut animals = visitors();
        let count = 80;
        w.state_mut()
            .release(&mut animals, cells, g.clone(), count, SimTime::ZERO);
        let radius = w.state().planet().body.radius() * animals.living_scale();
        let (mut near, mut seen) = (0, 0);
        for hour in 1..=5 * 24 {
            let until = days(hour as f64 / 24.0);
            w.state_mut().step_apart(&mut animals, until);
            if hour > 24 {
                let all = animals.animals().iter();
                near += all.filter(|a| by_water(&w, radius, a)).count();
                seen += animals.len();
            }
        }
        let water = animals.animals().iter().map(|a| a.water_left(g));
        let water = water.sum::<f64>() / animals.len() as f64;
        let drunk = animals.totals().drunk / count as f64 / 5.0;
        (near as f64 / seen as f64, water, drunk)
    };
    let mut shares = Vec::new();
    for (land, cells) in [("dry", &dry), ("wet", &wet)] {
        for (name, g) in [
            ("deer", AnimalGenome::deer()),
            ("brainless", AnimalGenome::browser()),
        ] {
            let (near, water, drunk) = stays(cells, &g);
            eprintln!(
                "{name} on {land} land ({} cells): {:.1}% of their time by water, {drunk:.2} kg \
                 drunk a day, {:.0}% of their water left",
                cells.len(),
                near * 100.0,
                water * 100.0,
            );
            shares.push((near, water));
        }
    }
    let [dry, dry_brainless, wet, _] = shares[..] else {
        unreachable!()
    };
    assert!(dry.0 > 1.5 * dry_brainless.0, "they came by chance");
    assert!(dry.0 > 1.5 * wet.0, "they came without a need");
    assert!(dry.1 > dry_brainless.1, "it did them no good");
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
