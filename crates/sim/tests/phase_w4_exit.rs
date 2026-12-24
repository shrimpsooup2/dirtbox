//! Phase W4 exit checks (design §4.10): animals and water. Every body's water
//! must be accounted for, and water must decide who can live where: snails
//! that can't shut themselves in belong to damp places, bodies with the
//! wrong salt don't survive the sea, heat has to be paid for in water, and
//! nothing that breathes lives without oxygen. The unit tests of
//! `animal::individual` try the same on single bodies, with one built for the
//! desert that never drinks.

use dirtbox_climate::StepMode;
use dirtbox_core::{SimTime, StepLevel};
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_organism::animal::{Animal, AnimalGenome};
use dirtbox_planet::Preset;
use dirtbox_sim::{Landscape, World, WorldConfig};

const DAY: f64 = 86_400.0;

/// A world with two years of weather behind it.
fn world(preset: Preset, living_scale: f64) -> World {
    under(preset, living_scale, 1.0)
}

/// The same under a star that is so many times as bright.
fn under(preset: Preset, living_scale: f64, bright: f64) -> World {
    let mut config = WorldConfig {
        seed: 7,
        grid_subdivision: 8,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(preset)
    };
    config.time.coarsest_step = StepLevel::new(12);
    config.animals.living_scale = Some(living_scale);
    config.planet.star.luminosity_factor *= bright;
    let mut w = World::with_spin_up(config, 2.0, &mut |_| {}).unwrap();
    w.set_climate_mode(StepMode::DailyMean);
    w
}

fn run_days(w: &mut World, days: f64) {
    let end = SimTime::from_seconds_ceil(w.state().now().seconds() + days * DAY);
    w.run_until(end);
}

/// Cells in and out of the sea at so many K.
fn cells(w: &World, sea: bool, warmth: std::ops::Range<f64>) -> Vec<CellId> {
    let s = w.state();
    s.grid
        .cells()
        .filter(|&c| s.terrain.is_ocean(c) == sea)
        .filter(|&c| warmth.contains(&s.climate.temperature[c as usize]))
        .collect()
}

/// The `n` cells of `among` where `what` is least.
fn least(mut among: Vec<CellId>, n: usize, what: impl Fn(CellId) -> f64) -> Vec<CellId> {
    among.sort_by(|&a, &b| what(a).total_cmp(&what(b)).then(a.cmp(&b)));
    among.truncate(n);
    assert_eq!(among.len(), n, "too few cells to choose from");
    among
}

fn check_water(a: &Animal) {
    let w = &a.waters;
    let kept = a.all_water() + w.lost();
    assert!(
        (w.gained() - kept).abs() <= 1e-9 * w.gained().max(kept),
        "animal {}: {} kg of water came in, {kept} kg is there or left",
        a.serial,
        w.gained()
    );
}

#[test]
fn every_body_accounts_for_its_water() {
    let run = || {
        let mut w = world(Preset::EarthModern, 1e-4);
        let land = cells(&w, false, 0.0..400.0);
        for g in [PlantGenome::moss(), PlantGenome::grass()] {
            w.state_mut().introduce_plants(&land, g, 0.05);
        }
        run_days(&mut w, 15.0);
        w.set_season_speed(1.0).unwrap();
        let s = w.state();
        let green = least(cells(&w, false, 283.0..300.0), 5, |c| {
            -s.vegetation.reachable_leaves(c, 0.08)
        });
        let quick = AnimalGenome {
            growth_rate: 4.0,
            ..AnimalGenome::grazer()
        };
        w.introduce_animals(&green, quick, 40);
        w.introduce_animals(&green, AnimalGenome::browser(), 20);
        run_days(&mut w, 100.0);
        w
    };
    let w = run();
    let animals = &w.state().animals;
    let totals = animals.totals();
    assert!(totals.births > 0, "nothing was born");
    for a in animals.animals() {
        check_water(a);
    }
    let sum = |f: fn(&Animal) -> f64| animals.animals().iter().map(f).sum::<f64>();
    let (drunk, food, made) = (
        sum(|a| a.waters.drunk),
        sum(|a| a.waters.food),
        sum(|a| a.waters.made),
    );
    eprintln!("{drunk:.1} kg drunk, {food:.1} kg in food, {made:.1} kg made");
    assert!(drunk > 0.0 && food > made && made > 0.0);
    // The same start gives the same end, water and all.
    assert_eq!(w.state_hash(), run().state_hash());
}

#[test]
fn snails_that_cannot_shut_themselves_in_belong_to_damp_places() {
    // Bare ground, so that only water decides (they can fast for weeks).
    let mut w = world(Preset::EarthModern, 1e-3);
    w.set_season_speed(1.0).unwrap();
    let mild = cells(&w, false, 285.0..303.0);
    let s = w.state();
    let rain = |c: CellId| s.climate.precipitation[c as usize];
    let dry = least(mild.clone(), 5, rain);
    let wet = least(mild, 5, |c| -rain(c));
    eprintln!(
        "rain: {:?} against {:?} mm/yr",
        dry.iter().map(|&c| rain(c) * 3.15e7).collect::<Vec<_>>(),
        wet.iter().map(|&c| rain(c) * 3.15e7).collect::<Vec<_>>()
    );
    let restless = AnimalGenome {
        dormancy: 0.0,
        ..AnimalGenome::grazer()
    };
    for (genome, shuts) in [(restless, false), (AnimalGenome::grazer(), true)] {
        let left = |w: &mut World, cells: &[CellId]| {
            let before = w.state().animals.totals().dried;
            w.introduce_animals(cells, genome.clone(), 50);
            run_days(w, 25.0);
            let dried = w.state().animals.totals().dried - before;
            // Those of the next place start afresh.
            1.0 - dried as f64 / 50.0
        };
        let mut a = world(Preset::EarthModern, 1e-3);
        a.set_season_speed(1.0).unwrap();
        let in_dry = left(&mut a, &dry);
        let mut b = world(Preset::EarthModern, 1e-3);
        b.set_season_speed(1.0).unwrap();
        let in_wet = left(&mut b, &wet);
        eprintln!("shuts {shuts}: {in_dry} live on in the desert, {in_wet} in the rain");
        assert!(in_wet > 0.9, "{in_wet}");
        if shuts {
            assert!(in_dry > 0.9, "{in_dry}");
            assert!(a.state().animals.stats().dormant > 25);
        } else {
            assert!(in_dry < 0.3, "{in_dry}");
        }
    }
}

#[test]
fn bodies_with_the_wrong_salt_do_not_live_in_the_sea() {
    let mut w = world(Preset::EarthModern, 1e-3);
    w.set_season_speed(1.0).unwrap();
    let mild = cells(&w, true, 283.0..300.0);
    let sea = least(mild, 5, |c| c as f64);
    let salty = AnimalGenome::filter_feeder();
    let mut fresh = salty.clone();
    fresh.fluids = 10.0;
    w.introduce_animals(&sea, salty, 40);
    run_days(&mut w, 4.0);
    let t = *w.state().animals.totals();
    assert_eq!(t.dried, 0, "the sea dried out its own");
    w.introduce_animals(&sea, fresh, 40);
    run_days(&mut w, 4.0);
    let t = *w.state().animals.totals();
    assert_eq!(t.dried, 40, "{} of 40 dried out", t.dried);
}

#[test]
fn heat_is_paid_for_in_water() {
    // Deer in the hottest places of Earth, and of an Earth whose star has grown
    // brighter: kg of water that they sweat and lose in all, a day.
    let costs = |bright: f64| {
        let mut w = under(Preset::EarthModern, 1e-3, bright);
        w.set_season_speed(1.0).unwrap();
        let s = w.state();
        let t = |c: CellId| s.climate.temperature[c as usize];
        let hot = least(cells(&w, false, 290.0..340.0), 4, |c| -t(c));
        let warmest = t(hot[0]) - 273.15;
        w.introduce_animals(&hot, AnimalGenome::browser(), 20);
        run_days(&mut w, 3.0);
        let animals = w.state().animals.animals();
        assert!(!animals.is_empty(), "none left at {warmest:.0} °C");
        let mean =
            |f: fn(&Animal) -> f64| animals.iter().map(f).sum::<f64>() / animals.len() as f64 / 3.0;
        let (sweat, all) = (mean(|a| a.waters.sweat), mean(|a| a.waters.lost()));
        eprintln!("{warmest:.1} °C: {sweat:.2} kg of sweat a day, {all:.2} kg lost in all");
        (warmest, sweat, all)
    };
    let (earth, sweat, all) = costs(1.0);
    let (hotter, more_sweat, more) = costs(1.1);
    assert!(hotter > earth + 5.0, "{hotter} against {earth} °C");
    // A resting body of 60 kg needs a litre or more at 35 °C.
    assert!(more_sweat > 1.0 && more_sweat > 4.0 * sweat);
    // It saves some of that on its urine, but not all.
    assert!(more > 1.1 * all, "{more} against {all}");
}

#[test]
fn nothing_that_breathes_lives_on_a_world_without_oxygen() {
    let mut w = world(Preset::EarlyEarth, 1e-3);
    w.set_season_speed(1.0).unwrap();
    let land = least(cells(&w, false, 275.0..310.0), 4, |c| c as f64);
    w.introduce_animals(&land, AnimalGenome::browser(), 10);
    w.introduce_animals(&land, AnimalGenome::grazer(), 10);
    run_days(&mut w, 4.0);
    let t = w.state().animals.totals();
    assert_eq!((t.suffocated, w.state().animals.len()), (20, 0));
}
