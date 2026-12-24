//! Phase W5 exit checks (design §4.10): water on the living surface. Where an
//! animal stands decides whether it swims, what it eats and what it drinks,
//! and a river is as wide to cross as it really is. (That thirst leads animals
//! to water is for brains, and is checked in `phase5_exit`.)

use std::collections::HashMap;

use dirtbox_climate::StepMode;
use dirtbox_core::{SimTime, StepLevel};
use dirtbox_grid::CellId;
use dirtbox_organism::animal::genome::PartGene;
use dirtbox_organism::animal::surface::{Flat, Reach, meets, nearest, rivers};
use dirtbox_organism::animal::{Animal, AnimalGenome, Medium, PartKind, Physiology};
use dirtbox_planet::Preset;
use dirtbox_sim::{Landscape, World, WorldConfig};

/// Every animal steps this often, s.
const STEP: u64 = 4;
/// Rivers narrower than this many times its reach are no hindrance.
const LEAPS: f64 = 4.0;

fn world(living_scale: f64) -> World {
    let mut config = WorldConfig {
        seed: 7,
        grid_subdivision: 8,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    config.time.finest_step = StepLevel::for_max_seconds(
        STEP as f64,
        config.time.finest_step,
        config.time.coarsest_step,
    );
    config.time.coarsest_step = config.time.finest_step;
    config.animals.living_scale = Some(living_scale);
    let mut w = World::with_spin_up(config, 2.0, &mut |_| {}).unwrap();
    w.set_climate_mode(StepMode::DailyMean);
    w.set_season_speed(1.0).unwrap();
    w
}

/// Mild land with the widest rivers.
fn widest_rivers(w: &World, n: usize) -> Vec<CellId> {
    let s = w.state();
    let mut cells: Vec<CellId> = s
        .grid
        .cells()
        .filter(|&c| !s.terrain.is_ocean(c) && s.climate.temperature[c as usize] > 285.0)
        .collect();
    let width = |c: CellId| s.climate.land.river(c as usize).width;
    cells.sort_by(|&a, &b| width(b).total_cmp(&width(a)).then(a.cmp(&b)));
    cells.truncate(n);
    cells
}

/// The open rivers in `cell` that an animal of this reach can't step or jump
/// over, on flat ground around its centre.
fn barriers(w: &World, cell: CellId, reach: f64) -> (Flat, Vec<Reach>) {
    let s = w.state();
    let radius = s.planet().body.radius() * s.animals.living_scale();
    let flat = Flat::around(&s.grid, cell, radius);
    let ice = &s.climate.lakes.river_ice;
    let lines = rivers(&s.grid, &s.terrain, &s.climate, &flat, cell, LEAPS * reach)
        .filter(|r| ice[r.source as usize] == 0.0)
        .collect();
    (flat, lines)
}

fn reach(a: &Animal, g: &AnimalGenome) -> f64 {
    Physiology::new(g, a.lean, a.fat, Medium::Land, 1.0).reach
}

/// What a crowd of animals did.
struct Walks {
    crossed: u64,
    /// Steps that ended on a river bank.
    banks: usize,
    world: World,
}

/// Sets `count` animals down by the rivers and watches every step they take for
/// so many steps.
fn watch(g: &AnimalGenome, living_scale: f64, count: usize, steps: usize) -> Walks {
    let mut w = world(living_scale);
    let cells = widest_rivers(&w, 5);
    w.introduce_animals(&cells, g.clone(), count);
    let mut before: HashMap<u64, Animal> = HashMap::new();
    let (mut dry, mut wet, mut banks) = (0, 0, 0);
    for _ in 0..steps {
        let next = SimTime::from_seconds_ceil(w.state().now().seconds() + STEP as f64);
        w.run_until(next);
        let after: HashMap<u64, Animal> = {
            let animals = w.state().animals.animals();
            animals.iter().map(|a| (a.serial, a.clone())).collect()
        };
        for (serial, a) in &after {
            let Some(b) = before.get(serial) else {
                continue;
            };
            if b.ford.is_some() || a.ford.is_some() {
                wet += 1;
                continue;
            }
            // Its feet stayed dry, so no river may have lain in its way.
            dry += 1;
            let reach = reach(b, g);
            let (flat, lines) = barriers(&w, a.cell, reach);
            let (from, to) = (flat.of(b.position), flat.of(a.position));
            assert!(
                b.cell != a.cell || meets(lines.iter().copied(), from, to).is_none(),
                "animal {serial} walked over a river"
            );
            banks += nearest(lines.into_iter(), to).is_some_and(|n| n.0 < 0.2 * reach) as usize;
        }
        before = after;
    }
    let crossed = w.state().animals.totals().crossings;
    eprintln!("{dry} steps on dry land ({banks} on banks), {wet} in rivers, {crossed} crossed");
    Walks {
        crossed,
        banks,
        world: w,
    }
}

#[test]
fn a_snail_never_gets_across_a_river() {
    let mut snail = AnimalGenome::grazer();
    snail.activity = 1.0;
    let walks = watch(&snail, 1e-5, 60, 4_000);
    assert_eq!(walks.crossed, 0);
    assert!(walks.banks > 500, "only {} came to a bank", walks.banks);
}

#[test]
fn a_swimmer_crosses_rivers_at_their_real_width() {
    let mut otter = AnimalGenome::browser();
    otter.adult_mass = 8.0;
    otter.offspring_mass = 0.5;
    otter.activity = 1.0;
    otter.parts.push(PartGene {
        kind: PartKind::Fin,
        weight: 0.04,
        a: 0.0,
        b: 0.0,
    });
    let walks = watch(&otter, 3e-4, 20, 4_000);
    assert!(walks.crossed > 20, "{}", walks.crossed);
    // They swam hundreds of metres in cells that are no wider.
    let s = walks.world.state();
    let c = widest_rivers(&walks.world, 1)[0];
    let across = s.grid.area(c).sqrt() * s.planet().body.radius() * s.animals.living_scale();
    let widest = s.climate.land.river(c as usize).width;
    assert!(widest > across, "{widest} m against {across} m");
}
