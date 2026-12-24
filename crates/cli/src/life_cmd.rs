//! `dirtbox life`: run the microbial era headless and report what evolves.

use std::time::Instant;

use dirtbox_chemistry::{Milestone, Module, pool};
use dirtbox_climate::StepMode;
use dirtbox_core::SimTime;
use dirtbox_organism::animal::{AnimalGenome, FoodKind};
use dirtbox_organism::{GrowthForm, KINDS, PlantGenome};
use dirtbox_planet::Preset;
use dirtbox_sim::{EvolutionSettings, Landscape, World, WorldConfig};

pub struct LifeRun {
    /// Random terrain instead of a tectonic history (quicker to make).
    pub noise_terrain: bool,
    pub preset: Preset,
    pub years: f64,
    pub subdivision: u32,
    pub seed: u64,
    pub mutation: f64,
    pub structural: f64,
    pub until: Option<Milestone>,
    pub report_years: f64,
    /// Plant these on every land cell at the start: moss, grass, tree or mix.
    pub plants: Option<String>,
    pub time_lapse: Option<f64>,
    /// Release animals of this kind (grazer, browser, hare or filter) once the
    /// plants have had `animals_after` years to grow.
    pub animals: Option<String>,
    pub animal_count: usize,
    pub animals_after: f64,
}

/// An animal archetype by name.
pub fn animal_by_name(name: &str) -> Result<AnimalGenome, String> {
    match name {
        "grazer" | "snail" => Ok(AnimalGenome::grazer()),
        "browser" | "deer" => Ok(AnimalGenome::browser()),
        "hare" | "desert-hare" => Ok(AnimalGenome::desert_hare()),
        "filter" | "filter-feeder" => Ok(AnimalGenome::filter_feeder()),
        other => Err(format!(
            "unknown animals `{other}`: grazer, browser, hare or filter"
        )),
    }
}

pub fn milestone_by_name(name: &str) -> Result<Milestone, String> {
    let key = name.to_lowercase().replace(['-', '_', ' '], "");
    Milestone::targets()
        .into_iter()
        .find(|m| {
            m.label()
                .to_lowercase()
                .replace([' ', '(', ')', '-'], "")
                .starts_with(&key)
        })
        .ok_or_else(|| {
            let names: Vec<String> = Milestone::targets().iter().map(|m| m.label()).collect();
            format!(
                "unknown milestone `{name}`; choose one of: {}",
                names.join(", ")
            )
        })
}

pub fn run(cfg: LifeRun) -> Result<(), String> {
    let mut config = WorldConfig {
        seed: cfg.seed,
        grid_subdivision: cfg.subdivision,
        evolution: EvolutionSettings {
            mutation_multiplier: cfg.mutation,
            structural_multiplier: cfg.structural,
            ..Default::default()
        },
        ..WorldConfig::from_preset(cfg.preset)
    };
    if cfg.noise_terrain {
        config.landscape = Landscape::Noise;
    }
    let animals = cfg.animals.as_deref().map(animal_by_name).transpose()?;
    let started = Instant::now();
    let mut world = World::with_spin_up(config, 3.0, &mut |_| {})?;
    world.set_climate_mode(StepMode::DailyMean);
    if let Some(t) = cfg.time_lapse {
        world.state_mut().set_vegetation_time_lapse(t);
    }
    if let Some(kind) = &cfg.plants {
        let genomes = if kind == "mix" {
            PlantGenome::modern()
        } else {
            kind.split(',')
                .map(|name| {
                    PlantGenome::named(name.trim()).ok_or_else(|| {
                        let known: Vec<&str> = KINDS.iter().map(|(name, _)| *name).collect();
                        format!(
                            "unknown plants `{name}`: mix, or any of {}",
                            known.join(", ")
                        )
                    })
                })
                .collect::<Result<_, _>>()?
        };
        let land: Vec<u32> = {
            let s = world.state();
            s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect()
        };
        for g in genomes {
            world.state_mut().introduce_plants(&land, g, 0.05);
        }
    }
    let s = world.state();
    println!(
        "{} · {} cells · spin-up {:.1} s",
        cfg.preset.name(),
        s.grid.cell_count(),
        started.elapsed().as_secs_f64()
    );
    let year_sim = s.calendar().year_length / s.time_model().season_speed;
    let accel = s.time_model().geologic_acceleration;
    let mut printed_events = 0;
    let started = Instant::now();
    let mut year = 0.0;
    println!(
        "{:>7} {:>10} {:>7} {:>6} {:>9} {:>9} {:>9} {:>8}  dominant metabolisms",
        "year", "biomass", "strains", "cells", "O₂ ppm", "CH₄ ppm", "CO₂ ppm", "T °C"
    );
    let mut released = false;
    while year < cfg.years {
        if let Some(g) = &animals
            && !released
            && year >= cfg.animals_after
        {
            release(&mut world, g.clone(), cfg.animal_count);
            released = true;
        }
        let mut next = (year + cfg.report_years).min(cfg.years);
        if animals.is_some() && !released && year < cfg.animals_after {
            next = next.min(cfg.animals_after);
        }
        year = next;
        let end = SimTime::from_seconds_ceil(year * year_sim);
        let start_now = world.state().now();
        if let Some(m) = cfg.until {
            let left = (end.seconds() - start_now.seconds()) / year_sim;
            world.run_until_milestone(m, left, None);
        } else {
            world.run_until(end);
        }
        let s = world.state();
        let life = &s.life;
        let st = life.stats();
        let a = &s.planet().atmosphere;
        let mut mods: Vec<(Module, f64)> = Module::ALL
            .iter()
            .map(|&m| (m, st.module_biomass[m.index()]))
            .filter(|x| x.1 > 0.0)
            .collect();
        mods.sort_by(|x, y| y.1.total_cmp(&x.1));
        let mods: Vec<String> = mods
            .iter()
            .take(4)
            .map(|(m, b)| format!("{} {:.0}%", short(*m), 100.0 * b / st.biomass.max(1e-30)))
            .collect();
        let summary = s.climate.summary(&s.grid, &s.terrain);
        let now_years = s.now().seconds() / year_sim;
        println!(
            "{:>7.1} {:>10.3e} {:>7} {:>6} {:>9.3} {:>9.3} {:>9.0} {:>8.1}  {}",
            now_years,
            st.biomass,
            st.strains,
            st.occupied_cells,
            a.ppm(a.o2),
            a.ppm(a.ch4),
            a.ppm(a.co2),
            summary.mean_temperature - 273.15,
            mods.join(", ")
        );
        let gt = |mol: f64| mol * 12e-15;
        let [sea, marsh, mud, lake, depths, soil] = st.habitat_biomass.map(gt);
        let marshes = marsh + mud;
        println!(
            "        microbes, Gt C: sea {sea:.3} · soil {soil:.3} · marshes {marshes:.3} · lakes {:.3} · methane {:.1} Mt/yr, {:.0}% from marshes",
            lake + depths,
            st.methane.iter().sum::<f64>() * 16e-12,
            100.0 * (st.methane[1] + st.methane[2]) / st.methane.iter().sum::<f64>().max(1e-30)
        );
        // Road to multicellularity: biomass-weighted colony traits.
        let (mut adh, mut dif, mut w) = (0.0, 0.0, 0.0);
        for (_, r) in life.registry().iter() {
            adh += r.genome.adhesion as f64 * r.biomass;
            dif += r.genome.differentiation as f64 * r.biomass;
            w += r.biomass;
        }
        if w > 0.0 {
            println!(
                "        microbes: mean stickiness {:.2} · specialised cells {:.2}",
                adh / w,
                dif / w
            );
        }
        let v = s.vegetation.stats();
        if v.biomass > 0.0 {
            let forms: Vec<String> = GrowthForm::ALL
                .iter()
                .zip(v.form_biomass)
                .filter(|x| x.1 > 0.0)
                .map(|(f, b)| format!("{} {:.0}%", f.label(), 100.0 * b / v.biomass))
                .collect();
            println!(
                "        plants: {:.3e} mol C · green land {:.0}% · forest {:.0}% · tallest {:.1} m · {} lineages · NPP {:.2e}/plant-yr · {}",
                v.biomass,
                100.0 * v.green_land,
                100.0 * v.forest_land,
                v.tallest,
                v.lineages,
                v.npp,
                forms.join(", ")
            );
        }
        if v.peat > 0.0 {
            println!(
                "        peat: {:.2} Gt C on {:.1} million km²",
                gt(v.peat),
                v.peatland * 1e-12
            );
        }
        let animals = &s.animals;
        if animals.registry().total_ever() > 0 {
            let st = animals.stats();
            let t = animals.totals();
            let eaten: Vec<String> = FoodKind::ALL
                .iter()
                .filter(|k| t.eaten[k.index()] > 0.0)
                .map(|k| {
                    format!(
                        "{} {:.0}%",
                        k.label(),
                        100.0 * t.eaten[k.index()] / t.eaten.iter().sum::<f64>()
                    )
                })
                .collect();
            let died: Vec<String> = t
                .deaths()
                .iter()
                .filter(|d| d.1 > 0)
                .map(|(why, n)| format!("{n} {}", why.label()))
                .collect();
            println!(
                "        animals: {} ({} adults, {} shut down) · {} lineages · mean {} · born {} · died {} · drunk {:.0} kg · gen {} · diet {} · living radius {:.0} m",
                st.count,
                st.adults,
                st.dormant,
                st.lineages,
                mass(st.mean_mass),
                t.births,
                if died.is_empty() {
                    "none".into()
                } else {
                    died.join(", ")
                },
                t.drunk,
                st.oldest_generation,
                eaten.join(", "),
                s.planet().body.radius() * animals.living_scale()
            );
        }
        for e in &life.events()[printed_events..] {
            println!(
                "        ★ year {:.1} (≈{:.0} kyr of evolution): {}",
                e.time / s.calendar().year_length,
                e.time / s.calendar().year_length * accel / 1e3,
                e.milestone.describe()
            );
        }
        printed_events = life.events().len();
        if let Some(m) = cfg.until
            && life.has_reached(m)
        {
            println!("Reached “{}”.", m.label());
            break;
        }
        if !life.is_alive()
            && life.has_reached(Milestone::LifeBegins)
            && !s.vegetation.is_alive()
            && s.animals.is_empty()
        {
            println!("Life died out.");
            break;
        }
    }
    let s = world.state();
    let ocean_cells: Vec<u32> = s.grid.cells().filter(|&c| s.terrain.is_ocean(c)).collect();
    let mean = |k: usize| {
        ocean_cells.iter().map(|&c| s.life.pool(c, k)).sum::<f64>()
            / ocean_cells.len().max(1) as f64
    };
    println!(
        "Ocean means (mol/m²): organics {:.3e} · H₂ {:.3e} · reductants {:.3e} · O₂ {:.3e} · N {:.3e} · P {:.3e}",
        mean(pool::ORGANICS),
        mean(pool::H2),
        mean(pool::REDUCTANTS),
        mean(pool::O2),
        mean(pool::NITROGEN),
        mean(pool::PHOSPHORUS)
    );
    let land_cells: Vec<u32> = s.grid.cells().filter(|&c| !s.terrain.is_ocean(c)).collect();
    let land_mean = |k: usize| {
        land_cells.iter().map(|&c| s.life.pool(c, k)).sum::<f64>() / land_cells.len().max(1) as f64
    };
    println!(
        "Soil means (mol/m²): organics {:.3e} · N {:.3e} · P {:.3e}",
        land_mean(pool::ORGANICS),
        land_mean(pool::NITROGEN),
        land_mean(pool::PHOSPHORUS)
    );
    if s.vegetation.is_alive()
        && let Some(year) = &s.climate.stats.last_year
    {
        println!("Vegetation by climate zone (land):");
        let mut zones = year.zones.to_vec();
        zones.sort_by_key(|z| z.label());
        zones.dedup();
        for z in zones {
            let cells: Vec<u32> = land_cells
                .iter()
                .copied()
                .filter(|&c| year.zones[c as usize] == z)
                .collect();
            if cells.is_empty() {
                continue;
            }
            let k = cells.len() as f64;
            let lai = cells
                .iter()
                .map(|&c| s.vegetation.leaf_area()[c as usize])
                .sum::<f64>()
                / k;
            let height = cells
                .iter()
                .map(|&c| s.vegetation.canopy_height(c))
                .sum::<f64>()
                / k;
            let bio = cells.iter().map(|&c| s.vegetation.biomass(c)).sum::<f64>() / k;
            println!(
                "  {:<14} {:>5} cells · LAI {:>5.2} · canopy {:>5.1} m · {:>8.1} mol C/m²",
                z.label(),
                cells.len(),
                lai,
                height,
                bio
            );
        }
    }
    let st = s.life.stats();
    println!(
        "Productivity {:.2e} mol C/yr · organics {:.2e} mol · buried {:.2e} mol · strains ever {} · wall {:.1} s",
        st.productivity,
        st.organics,
        st.buried,
        s.life.registry().total_ever(),
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Releases `count` animals spread over the cells that suit them best: the
/// most reachable leaves for biters on land, the most plankton for filter
/// feeders.
fn release(world: &mut World, genome: AnimalGenome, count: usize) {
    let s = world.state();
    let filter = genome.param(dirtbox_organism::animal::PartKind::Mouth, |p| p.b) > 0.5;
    let reach = 0.3 * (genome.adult_mass as f64).powf(1.0 / 3.0);
    let mut cells: Vec<(u32, f64)> = s
        .grid
        .cells()
        .filter(|&c| s.terrain.is_ocean(c) == filter)
        .map(|c| {
            let food = if filter {
                s.life.biomass(c)
            } else {
                s.vegetation.reachable_leaves(c, reach)
            };
            (c, food)
        })
        .collect();
    cells.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    cells.truncate((count / 10).max(1));
    let cells: Vec<u32> = cells.into_iter().map(|c| c.0).collect();
    world.introduce_animals(&cells, genome, count);
    println!(
        "        released {count} animals into {} cells (living radius {:.0} m)",
        cells.len(),
        world.state().planet().body.radius() * world.state().animals.living_scale()
    );
}

fn mass(kg: f64) -> String {
    match kg {
        m if m < 1e-3 => format!("{:.0} mg", m * 1e6),
        m if m < 1.0 => format!("{:.1} g", m * 1e3),
        m => format!("{m:.1} kg"),
    }
}

fn short(m: Module) -> &'static str {
    match m {
        Module::Fermentation => "ferm",
        Module::Methanogenesis => "meth",
        Module::Chemosynthesis => "chemo",
        Module::AnoxygenicPhotosynthesis => "anoxPS",
        Module::OxygenicPhotosynthesis => "oxyPS",
        Module::AerobicRespiration => "aerobic",
        Module::NitrogenFixation => "Nfix",
        Module::Phagocytosis => "phago",
    }
}
