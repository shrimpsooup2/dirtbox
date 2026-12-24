//! `dirtbox geology`: grow a planet by plate tectonics, then jump it through
//! deep time under its own climate.

use std::time::Instant;

use dirtbox_climate::StepMode;
use dirtbox_geology::GenerateOptions;
use dirtbox_planet::Preset;
use dirtbox_sim::{Landscape, World, WorldConfig};

pub struct GeologyRun {
    pub preset: Preset,
    pub seed: u64,
    pub subdivision: u32,
    /// Tectonic history before the world begins, Myr (default: as long as
    /// this planet needs).
    pub history: Option<f64>,
    /// Time to run after that, and between printed lines, Myr.
    pub myr: f64,
    pub step: f64,
    /// Whether volcanoes and weathering change the air's CO₂.
    pub carbon_cycle: bool,
    /// Mantle flow relative to normal.
    pub vigour: Option<f64>,
}

pub fn run(cfg: GeologyRun) -> Result<(), String> {
    if !(cfg.step > 0.0 && cfg.myr >= 0.0 && cfg.history.is_none_or(|h| h >= 0.0)) {
        return Err("--step must be > 0; --myr and --history ≥ 0".into());
    }
    let mut options = GenerateOptions::for_planet(&cfg.preset.params());
    options.history = cfg.history.unwrap_or(options.history);
    let history = options.history;
    let mut config = WorldConfig {
        seed: cfg.seed,
        grid_subdivision: cfg.subdivision,
        run_life: false,
        landscape: Landscape::Tectonic(options),
        ..WorldConfig::from_preset(cfg.preset)
    };
    config.climate.carbon_cycle = cfg.carbon_cycle;
    if let Some(v) = cfg.vigour {
        config.planet.interior.vigour = v;
    }
    let started = Instant::now();
    let mut world = World::with_spin_up(config, 4.0, &mut |_| {})?;
    world.set_climate_mode(StepMode::DailyMean);
    println!(
        "{} · {} cells · {:.0} Myr of history grown in {:.1} s",
        cfg.preset.name(),
        world.state().grid.cell_count(),
        history,
        started.elapsed().as_secs_f64()
    );
    println!(
        "{:>6} {:>6} {:>6} {:>9} {:>9} {:>7} {:>6} {:>7} {:>8} {:>9} {:>8} {:>7} {:>6}",
        "Myr",
        "plates",
        "cm/yr",
        "km²/yr",
        "age Myr",
        "high m",
        "land%",
        "vents",
        "volcanic",
        "weather",
        "CO₂ ppm",
        "T °C",
        "ice%"
    );
    let mut heard = f64::NEG_INFINITY;
    let mut done = 0.0;
    loop {
        report(&world, &mut heard);
        if done >= cfg.myr {
            break;
        }
        let step = cfg.step.min(cfg.myr - done);
        world.jump_geology(step, &mut |_| {});
        done += step;
    }
    println!("done in {:.1} s", started.elapsed().as_secs_f64());
    Ok(())
}

fn report(world: &World, heard: &mut f64) {
    let s = world.state();
    let g = s.geology.as_ref().expect("a tectonic world");
    let stats = &g.stats;
    for e in g.events.iter().filter(|e| e.time > *heard) {
        if heard.is_finite() {
            println!("       {:7.1} Myr: {}", e.time, e.describe());
        }
    }
    *heard = g.time;
    let climate = s.climate.summary(&s.grid, &s.terrain);
    let air = &s.planet().atmosphere;
    println!(
        "{:6.0} {:6} {:6.2} {:9.2} {:9.0} {:7.0} {:6.1} {:7.1} {:8.2} {:9.2} {:8.0} {:7.1} {:6.1}",
        g.time,
        stats.plates,
        stats.mean_speed * 100.0,
        stats.spreading / 1e6,
        stats.ocean_age,
        stats.highest,
        (1.0 - s.terrain.ocean_fraction(&s.grid)) * 100.0,
        s.terrain.vents.iter().sum::<f64>(),
        s.planet().terrain.tectonic_activity,
        s.climate.weathering(&s.grid, &s.terrain, s.planet()),
        air.co2 / air.pressure_bar() * 1e6,
        climate.mean_temperature - 273.15,
        climate.ice_fraction * 100.0,
    );
}
