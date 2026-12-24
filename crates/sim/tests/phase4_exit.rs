//! Phase 4 exit checks (design §13): animals' energy budgets balance, they
//! grow up and breed when fed, and starve on the time their reserves allow
//! when not; matter stays conserved and runs replay exactly.

use dirtbox_chemistry::moles_per_bar;
use dirtbox_climate::StepMode;
use dirtbox_core::{SimTime, StepLevel};
use dirtbox_organism::animal::{Animal, AnimalGenome, Medium, Physiology};
use dirtbox_organism::{PlantGenome, animal::individual::STARVATION_LIMIT};
use dirtbox_planet::Preset;
use dirtbox_sim::{Landscape, World, WorldConfig};

const DAY: f64 = 86_400.0;

/// A green Earth (moss and grass on the land, grown for a few years), then
/// switched to real-time seasons for the animals.
fn world(plants: bool, tweak: impl FnOnce(&mut WorldConfig)) -> World {
    let mut config = WorldConfig {
        seed: 11,
        grid_subdivision: 8,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    // Slow, idle animals may step every ~17 minutes (their guts still set
    // a finer step when they need one).
    config.time.coarsest_step = StepLevel::new(12);
    config.animals.living_scale = Some(1e-5);
    tweak(&mut config);
    let mut w = World::with_spin_up(config, 2.0, &mut |_| {}).unwrap();
    w.set_climate_mode(StepMode::DailyMean);
    if plants {
        let land: Vec<u32> = {
            let s = w.state();
            s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect()
        };
        for g in [PlantGenome::moss(), PlantGenome::grass()] {
            w.state_mut().introduce_plants(&land, g, 0.05);
        }
        run_sim_days(&mut w, 3.0 * 5.07);
    }
    w.set_season_speed(1.0).unwrap();
    w
}

fn run_sim_days(w: &mut World, days: f64) {
    let end = SimTime::from_seconds_ceil(w.state().now().seconds() + days * DAY);
    w.run_until(end);
}

/// Land cells at 283–298 K, richest in leaves a small grazer can reach.
fn pastures(w: &World, n: usize) -> Vec<u32> {
    let s = w.state();
    let mut cells: Vec<(u32, f64)> = s
        .grid
        .cells()
        .filter(|&c| {
            let t = s.climate.temperature[c as usize];
            !s.terrain.is_ocean(c) && (283.0..298.0).contains(&t)
        })
        .map(|c| (c, s.vegetation.reachable_leaves(c, 0.08)))
        .collect();
    cells.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    cells.truncate(n);
    cells.into_iter().map(|c| c.0).collect()
}

/// A small, quick-growing leaf grazer (an insect-paced snail).
fn grazer() -> AnimalGenome {
    let mut g = AnimalGenome::grazer();
    g.growth_rate = 4.0;
    g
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

fn check_ledger(a: &Animal) {
    let l = &a.ledger;
    let energy_in = l.inherited + l.absorbed;
    let energy_out = a.energy() + l.spent() + l.offspring;
    assert!(
        (energy_in - energy_out).abs() <= 1e-9 * energy_in,
        "animal {}: energy in {energy_in} J, out {energy_out} J",
        a.serial
    );
    let carbon_in = l.born_carbon + l.eaten_carbon;
    let carbon_out = a.carbon() + l.respired + l.egested + l.passed_on;
    assert!(
        (carbon_in - carbon_out).abs() <= 1e-9 * carbon_in,
        "animal {}: carbon in {carbon_in}, out {carbon_out}",
        a.serial
    );
}

#[test]
fn fed_animals_balance_their_budgets_grow_up_and_breed() {
    let mut w = world(true, |_| {});
    let cells = pastures(&w, 6);
    assert_eq!(cells.len(), 6);
    let g = grazer();
    let newborn = g.offspring_mass as f64;
    w.introduce_animals(&cells, g, 60);
    let c0 = carbon(&w);
    let mut leaves0 = 0.0;
    for &c in &cells {
        leaves0 += w.state().vegetation.reachable_leaves(c, 0.08);
    }
    run_sim_days(&mut w, 150.0);
    let s = w.state();
    let animals = &s.animals;
    let stats = animals.stats();
    let totals = animals.totals();
    eprintln!(
        "{} animals ({} adults, {} lineages), births {}, starved {}, aged {}, \
         generation {}, mean mass {:.2e} kg, eaten {:?}, removed {:?}",
        stats.count,
        stats.adults,
        stats.lineages,
        totals.births,
        totals.starved,
        totals.aged,
        stats.oldest_generation,
        stats.mean_mass,
        totals.eaten,
        totals.removed
    );
    // Every body's books balance: energy and carbon.
    for a in animals.animals() {
        check_ledger(a);
    }
    // They bred, and the young grew.
    assert!(totals.births > 0, "no births");
    let grown = animals
        .animals()
        .iter()
        .filter(|a| a.generation > 0)
        .map(|a| a.mass())
        .fold(0.0, f64::max);
    assert!(
        grown > 5.0 * newborn,
        "young grew to {grown} kg from {newborn}"
    );
    assert!(stats.count > 0);
    // Each one's eating stands for many: grazing pressure is scaled up.
    assert!(totals.removed[0] > 1e3 * totals.eaten[0]);
    let mut leaves1 = 0.0;
    for &c in &cells {
        leaves1 += s.vegetation.reachable_leaves(c, 0.08);
    }
    eprintln!("reachable leaves in the pastures: {leaves0:.3} → {leaves1:.3} mol C m⁻²");
    // Carbon is conserved across air, microbes, plants and animals.
    let drift = carbon(&w) - c0;
    eprintln!("carbon drift {drift:.3e} mol of {c0:.3e}");
    assert!(drift.abs() < 1e-9 * c0, "drift {drift:e}");
}

#[test]
fn hungry_animals_starve_on_the_time_their_reserves_allow() {
    // Bare ground: not even a crust of algae to graze on.
    let mut w = world(false, |c| c.seed_life = false);
    // Tropical land, where the temperature holds through the weeks it takes.
    let cells: Vec<u32> = {
        let s = w.state();
        s.grid
            .cells()
            .filter(|&c| !s.terrain.is_ocean(c) && s.grid.latitude(c).abs() < 0.2)
            .take(4)
            .collect()
    };
    assert_eq!(cells.len(), 4);
    let mut warm = AnimalGenome::browser();
    warm.repair = 0.5;
    let c0 = carbon(&w);
    for g in [AnimalGenome::grazer(), warm] {
        // What its reserves should last at rest: fat, glycogen and the lean
        // tissue it can lose, over its upkeep.
        let lean = (g.maturity as f64 * g.adult_lean()).max(g.offspring_lean());
        let fat = 0.5 * g.fat_capacity(lean);
        let p = Physiology::new(&g, lean, fat, Medium::Land, 1.0);
        // At rest in each cell, its reserves should last this long.
        let reserves = fat * 577e3
            + 0.5 * lean * 470e3
            + (1.0 - STARVATION_LIMIT) * lean * dirtbox_organism::animal::body::LEAN_J_PER_KG;
        let lasts: Vec<f64> = cells
            .iter()
            .map(|&c| {
                let t = w.state().climate.temperature[c as usize];
                let upkeep = if g.endothermy >= 0.5 {
                    p.resting.max(p.conductance * (310.0 - t))
                } else {
                    p.resting * Physiology::thermal_factor(&g, t)
                };
                reserves / upkeep / DAY
            })
            .collect();
        let shortest = lasts.iter().copied().fold(f64::INFINITY, f64::min);
        let longest = lasts.iter().copied().fold(0.0, f64::max);
        let before = w.state().animals.totals().starved;
        let start = w.state().now().seconds();
        w.introduce_animals(&cells, g, 8);
        // Run until they have all died, checking the books as they go.
        let step = 0.02 * shortest;
        let (mut first, mut last) = (None, None);
        while last.is_none() && (w.state().now().seconds() - start) / DAY < 5.0 * longest {
            run_sim_days(&mut w, step);
            for a in w.state().animals.animals() {
                check_ledger(a);
            }
            let dead = w.state().animals.totals().starved - before;
            let t = (w.state().now().seconds() - start) / DAY;
            if dead > 0 && first.is_none() {
                first = Some(t);
            }
            if dead == 8 {
                last = Some(t);
            }
        }
        let (first, last) = (first.unwrap(), last.expect("all starve"));
        eprintln!(
            "starved after {first:.1}–{last:.1} days; reserves at rest last {shortest:.1}–{longest:.1}"
        );
        // Moving and (in the cold) keeping warm cost more than rest; a
        // shrinking body costs less.
        assert!(first > 0.4 * shortest, "{first} vs {shortest}");
        assert!(last < 1.3 * longest, "{last} vs {longest}");
    }
    // Their bodies went back to the soil; nothing was lost.
    let drift = carbon(&w) - c0;
    assert!(drift.abs() < 1e-9 * c0, "drift {drift:e}");
}

#[test]
fn animals_replay_exactly() {
    let run = || {
        let mut w = world(true, |c| c.seed = 3);
        let cells = pastures(&w, 3);
        w.introduce_animals(&cells, grazer(), 30);
        run_sim_days(&mut w, 20.0);
        (w.state_hash(), w.state().animals.len())
    };
    let (a, n) = run();
    let (b, _) = run();
    assert!(n > 0);
    assert_eq!(a, b);
}
