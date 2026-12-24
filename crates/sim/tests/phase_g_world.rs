//! Phase G checks on whole worlds: plates under a simulated climate, with the
//! player's tools (design §4.9). The geology's own checks live in its crate.

use dirtbox_chemistry::moles_per_bar;
use dirtbox_climate::StepMode;
use dirtbox_core::SimTime;
use dirtbox_geology::GenerateOptions;
use dirtbox_grid::CellId;
use dirtbox_planet::{Brush, BrushMode, Preset};
use dirtbox_sim::{Landscape, World, WorldConfig};

/// A lifeless modern Earth on a small grid with a short past.
fn earth(seed: u64, carbon_cycle: bool) -> World {
    let mut config = WorldConfig {
        seed,
        grid_subdivision: 12,
        run_life: false,
        seed_life: false,
        landscape: Landscape::Tectonic(GenerateOptions {
            history: 60.0,
            ..Default::default()
        }),
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    config.climate.carbon_cycle = carbon_cycle;
    World::with_spin_up(config, 2.0, &mut |_| {}).unwrap()
}

/// Runs `years` planet years with daily-mean sunlight.
fn run(w: &mut World, years: f64) {
    w.set_climate_mode(StepMode::DailyMean);
    let s = w.state();
    let year = s.calendar().year_length / s.time_model().season_speed;
    let end = SimTime::from_seconds_ceil(s.now().seconds() + years * year);
    w.run_until(end);
}

/// The land cell with the most land around it: somewhere to raise mountains.
fn inland(w: &World) -> CellId {
    let s = w.state();
    s.grid
        .cells()
        .filter(|&c| !s.terrain.is_ocean(c))
        .max_by_key(|&c| {
            // Land cells within two steps.
            s.grid
                .neighbours(c)
                .iter()
                .flat_map(|&n| s.grid.neighbours(n))
                .filter(|&&n| !s.terrain.is_ocean(n))
                .count()
        })
        .unwrap()
}

/// All carbon of the rocks, the mantle and the air, mol.
fn carbon(w: &World) -> f64 {
    let s = w.state();
    let g = s.geology.as_ref().unwrap();
    let air = s.planet().atmosphere.co2 * moles_per_bar(s.planet()) + s.sea_carbon.carbon;
    g.crust_carbon(&s.grid) + g.mantle.carbon + air
}

#[test]
fn carbon_moves_between_rock_and_air_and_none_is_lost() {
    let mut w = earth(1, true);
    let before = carbon(&w);
    let air = w.state().planet().atmosphere.co2;
    w.set_tectonic_speed(1_000.0);
    run(&mut w, 1.0);
    w.jump_geology(12.0, &mut |_| {});
    let at = inland(&w);
    w.supervolcano(at, 5_000.0);
    run(&mut w, 0.5);
    assert!(w.state().planet().atmosphere.co2 != air, "nothing moved");
    let drift = (carbon(&w) / before - 1.0).abs();
    assert!(drift < 1e-10, "{drift:e}");
}

/// CO₂ (bar) and total erosion of a world 4 Myr on, with or without a new
/// mountain range.
fn after_a_range(seed: u64, raised: bool) -> (f64, f64) {
    let mut w = earth(seed, true);
    if raised {
        let centre = w.state().grid.position(inland(&w));
        w.apply_brush(&Brush {
            mode: BrushMode::Raise,
            centre,
            radius: 0.35,
            amount: 3_000.0,
        });
    }
    w.jump_geology(2.0, &mut |_| {});
    // The climate has settled on the new ground; now find the balance.
    w.jump_geology(2.0, &mut |_| {});
    let s = w.state();
    let erosion = s
        .grid
        .cells()
        .filter(|&c| !s.terrain.is_ocean(c))
        .map(|c| s.terrain.erosion[c as usize] * s.grid.area(c))
        .sum();
    (s.planet().atmosphere.co2, erosion)
}

#[test]
fn a_new_mountain_range_draws_down_co2() {
    // In 4 Myr the plates of any one world wander their own way (and its
    // volcanoes with them), so this takes the mean over four.
    let ratios: Vec<(f64, f64)> = std::thread::scope(|sc| {
        let worlds: Vec<_> = (2..6)
            .map(|seed| {
                sc.spawn(move || {
                    let (flat, steep) = (after_a_range(seed, false), after_a_range(seed, true));
                    (steep.0 / flat.0, steep.1 / flat.1)
                })
            })
            .collect();
        worlds.into_iter().map(|w| w.join().unwrap()).collect()
    });
    let mean = |f: fn(&(f64, f64)) -> f64| {
        (ratios.iter().map(|r| f(r).ln()).sum::<f64>() / ratios.len() as f64).exp()
    };
    let (co2, erosion) = (mean(|r| r.0), mean(|r| r.1));
    eprintln!("With a range: {co2:.2} × the CO₂, {erosion:.2} × the erosion {ratios:?}");
    assert!(erosion > 1.1, "{ratios:?}");
    assert!(co2 < 0.8, "{ratios:?}");
}

#[test]
fn the_players_landscaping_holds_on_a_living_crust() {
    let mut w = earth(3, false);
    let at = inland(&w);
    let centre = w.state().grid.position(at);
    let before = w.state().terrain.height_above_sea(at);
    let changed = w.apply_brush(&Brush {
        mode: BrushMode::Raise,
        centre,
        radius: 0.25,
        amount: 1_500.0,
    });
    assert!(changed.contains(&at));
    let raised = w.state().terrain.height_above_sea(at);
    assert!(
        (raised - before - 1_500.0).abs() < 100.0,
        "{before} → {raised}"
    );
    let sea = w.state().terrain.ocean_fraction(&w.state().grid);
    w.set_sea_level(w.state().terrain.sea_level() + 150.0);
    let flooded = w.state().terrain.ocean_fraction(&w.state().grid);
    assert!(flooded > sea, "{sea} → {flooded}");
    // A planet year is a thousand years of geology: nothing much moves.
    run(&mut w, 1.0);
    let s = w.state();
    let later = s.terrain.height_above_sea(at);
    assert!(
        (later - (raised - 150.0)).abs() < 100.0,
        "{raised} → {later}"
    );
    let still = s.terrain.ocean_fraction(&s.grid);
    assert!((still - flooded).abs() < 0.01, "{flooded} → {still}");
}

#[test]
fn plates_can_start_under_a_random_landscape() {
    let mut w = World::with_spin_up(
        WorldConfig {
            grid_subdivision: 12,
            run_life: false,
            seed_life: false,
            landscape: Landscape::Noise,
            ..WorldConfig::from_preset(Preset::EarthModern)
        },
        1.0,
        &mut |_| {},
    )
    .unwrap();
    let before = w.state().terrain.clone();
    w.start_geology();
    run(&mut w, 0.2);
    let s = w.state();
    let n = s.grid.cell_count() as f64;
    let moved = s
        .grid
        .cells()
        .map(|c| (s.terrain.height_above_sea(c) - before.height_above_sea(c)).abs())
        .sum::<f64>()
        / n;
    assert!(moved < 60.0, "the ground jumped by {moved} m");
    w.jump_geology(20.0, &mut |_| {});
    let g = w.state().geology.as_ref().unwrap();
    assert!(g.stats.mean_speed > 0.002, "{} m/yr", g.stats.mean_speed);
}

#[test]
fn tectonic_worlds_replay_exactly() {
    let play = |seed| {
        let mut w = earth(seed, true);
        w.set_tectonic_speed(500.0);
        run(&mut w, 0.3);
        let at = inland(&w);
        w.nudge_plate(at, 1.0, 5.0);
        w.add_hotspot(at, 2.0, 50.0);
        w.flood_basalt(at, 1e6);
        w.split_plate(at, 0.5, 5.0);
        w.jump_geology(11.0, &mut |_| {});
        w.state_hash()
    };
    let hashes: Vec<u64> = std::thread::scope(|s| {
        let runs: Vec<_> = [7, 7, 8].map(|k| s.spawn(move || play(k))).into();
        runs.into_iter().map(|r| r.join().unwrap()).collect()
    });
    assert_eq!(hashes[0], hashes[1]);
    assert_ne!(hashes[0], hashes[2]);
}

#[test]
fn a_pushed_plate_moves_like_one_with_a_strong_slab() {
    let mut w = earth(4, false);
    let at = inland(&w);
    let speed = |w: &World| {
        let g = w.state().geology.as_ref().unwrap();
        let x = w.state().grid.position(at);
        let p = g.map.plate[at as usize] as usize;
        // m per year, from radians per Myr.
        g.plates[p].spin.cross(x).length() * 6.371e6 * 1e-6
    };
    assert!(w.split_plate(at, 0.0, 10.0), "the plate should tear");
    let split = speed(&w);
    w.jump_geology(2.0, &mut |_| {});
    eprintln!(
        "{split:.3} m a year after the split, {:.3} later",
        speed(&w)
    );
    assert!((0.005..0.3).contains(&split), "{split} m a year");
}
