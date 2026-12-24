//! Star systems: two suns, a companion lighting the night, and life adapting
//! its pigments to the colour of its star's light.

use dirtbox_climate::StepMode;
use dirtbox_core::SimTime;
use dirtbox_organism::PlantGenome;
use dirtbox_planet::{Preset, Star};
use dirtbox_sim::{EvolutionSettings, Landscape, World, WorldConfig};

fn world(config: WorldConfig, mode: StepMode) -> World {
    let mut w = World::with_spin_up(config, 2.0, &mut |_| {}).unwrap();
    w.set_climate_mode(mode);
    w
}

fn run_years(w: &mut World, years: f64) {
    let s = w.state();
    let year = s.calendar().year_length / s.time_model().season_speed;
    let end = SimTime::from_seconds_ceil(s.now().seconds() + years * year);
    w.run_until(end);
}

#[test]
fn twin_suns_make_a_livable_climate() {
    let config = WorldConfig {
        grid_subdivision: 10,
        seed_life: false,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::TwinSuns)
    };
    let mut w = world(config, StepMode::DailyMean);
    run_years(&mut w, 1.0);
    let s = w.state();
    let summary = s.climate.summary(&s.grid, &s.terrain);
    eprintln!(
        "twin suns: mean {:.1} °C",
        summary.mean_temperature - 273.15
    );
    assert!((265.0..305.0).contains(&summary.mean_temperature));
    assert_eq!(s.planet().suns(s.planet_seconds()).len(), 2);
}

#[test]
fn a_distant_companion_lights_the_night_side() {
    let config = WorldConfig {
        grid_subdivision: 8,
        run_life: false,
        seed_life: false,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::DistantCompanion)
    };
    let mut w = world(config, StepMode::Diurnal);
    // Find an hour when the companion is up over part of the night side.
    let mut found = false;
    for hour in 1..200 {
        w.run_until(SimTime::from_seconds_ceil(hour as f64 * 3600.0 / 72.0));
        let s = w.state();
        let suns = s.planet().suns(s.planet_seconds());
        let lit_by_companion_only = s.grid.cells().any(|c| {
            let p = s.grid.position(c);
            p.dot(suns[0].direction) < -0.2 && s.climate.insolation[c as usize] > 0.1
        });
        if lit_by_companion_only {
            found = true;
            break;
        }
    }
    assert!(found, "the companion never lit the night side");
}

/// Biomass-weighted leaf pigment of a world's plants, nm.
fn mean_pigment(w: &World) -> f64 {
    let v = &w.state().vegetation;
    let (mut sum, mut weight) = (0.0, 0.0);
    for (_, r) in v.registry().iter() {
        sum += r.genome.pigment as f64 * r.biomass;
        weight += r.biomass;
    }
    sum / weight.max(1e-30)
}

#[test]
fn plants_adapt_their_pigments_to_a_red_star() {
    let evolve = |star: Star, distance: f64, seed: u64| {
        let mut config = WorldConfig {
            seed,
            grid_subdivision: 8,
            seed_life: false,
            evolution: EvolutionSettings {
                mutation_multiplier: 6.0,
                ..Default::default()
            },
            landscape: Landscape::Noise,
            ..WorldConfig::from_preset(Preset::EarthModern)
        };
        config.planet.star = star;
        config.planet.orbit.semi_major_axis = distance;
        config.vegetation.time_lapse = 100.0;
        let mut w = world(config, StepMode::DailyMean);
        w.set_climate_stride(5);
        let land: Vec<u32> = {
            let s = w.state();
            s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect()
        };
        w.state_mut()
            .introduce_plants(&land, PlantGenome::grass(), 0.05);
        // Seedlings wait for gaps, so a change takes many generations: over
        // eight seeds the shift was 5 nm after 1,000 plant years and 10 after
        // 2,000.
        let plant_years = |w: &World| w.state().vegetation.stats().plant_years;
        while plant_years(&w) < 2000 {
            run_years(&mut w, 1.0);
        }
        mean_pigment(&w)
    };
    // A 0.45 M☉ red dwarf, placed for Earth-like warmth.
    let red_dwarf = Star {
        mass: 0.45,
        activity: 0.3,
        ..Star::sun()
    };
    let distance = (red_dwarf.luminosity() / Star::sun().luminosity()).sqrt();
    // Evolution is a matter of chance: single worlds shift by 10 ± 5 nm, so
    // judge the mean of four pairs.
    let shifts: Vec<f64> = std::thread::scope(|s| {
        let runs: Vec<_> = (0..4)
            .map(|seed| {
                let (evolve, red_dwarf) = (&evolve, red_dwarf.clone());
                s.spawn(move || {
                    let sun = evolve(Star::sun(), 1.0, seed);
                    evolve(red_dwarf, distance, seed) - sun
                })
            })
            .collect();
        runs.into_iter().map(|r| r.join().unwrap()).collect()
    });
    let mean = shifts.iter().sum::<f64>() / shifts.len() as f64;
    eprintln!("leaf pigments shift {shifts:.0?} nm toward the red, {mean:.1} on average");
    assert!(mean > 4.0, "{shifts:?}");
}
