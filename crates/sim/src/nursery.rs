//! Where the instincts of the first animals come from (design §8). A species
//! that lives by its wits has had ages of selection behind it, so instead of
//! wiring brains by hand, the nursery raises them: it sets animals with many
//! different brains loose in a few small worlds, under the same physics as
//! everywhere else, and breeds from those that end up with the most energy.
//!
//! In every world two look-alike plants grow side by side, one of them
//! poisonous, and which of the two scents gives it away differs from world to
//! world. No inherited taste gets that right everywhere; learning can. Half of
//! the worlds are set in dry country, where leaves alone don't quench thirst.

use dirtbox_climate::StepMode;
use dirtbox_core::{Rng, SimTime, StepLevel};
use dirtbox_grid::CellId;
use dirtbox_organism::PlantGenome;
use dirtbox_organism::animal::brain::BrainGene;
use dirtbox_organism::animal::individual::FULL_STRENGTH;
use dirtbox_organism::animal::{Animal, AnimalGenome, AnimalParams, Animals, Medium, Physiology};
use dirtbox_planet::Preset;
use rayon::prelude::*;

use crate::world::{Landscape, World, WorldConfig};

const BREEDS: u64 = 0xB4EED;
/// Share of the brains that go on to the next round and have young.
const KEPT: f64 = 0.25;
/// Share of the young that have two parents.
const MIXED: f64 = 0.4;
/// Share of the young whose wiring changes, and not only its strengths.
const REWIRED: f64 = 0.5;
/// Synapses that the first brains start with.
const FIRST_SYNAPSES: usize = 8;
/// Times in a trial that the living are counted.
const COUNTS: usize = 24;
/// Most spreads of the field that a brain can stand above or below its middle,
/// so that one lucky round doesn't settle everything.
const FAR: f64 = 3.0;
/// Least that a brain's last round counts among all that it has done.
const NEWS: f64 = 0.3;
/// Longest step of an animal that hardly moves, s.
const LONGEST_STEP: f64 = 64.0;
/// Rain in dry lands, kg m⁻² s⁻¹ (a mm a day).
const DRY: f64 = 1.0 / 86_400.0;
/// Share of the leaves that are still green at most in the dry season.
const STILL_GREEN: f64 = 0.25;
/// Rounds that a brain must have done well in before it counts as the best.
const PROVEN: u32 = 3;

#[derive(Clone, Debug)]
pub struct NurseryOptions {
    pub seed: u64,
    /// Worlds that every brain is tried in, brains per round, and animals with
    /// each brain in each world.
    pub worlds: usize,
    pub brains: usize,
    pub animals: usize,
    /// Length of a trial, days of the animals' life.
    pub days: f64,
    /// Planet years for which the plants grow before the first trial.
    pub plant_years: f64,
}

impl Default for NurseryOptions {
    fn default() -> Self {
        Self {
            seed: 1,
            worlds: 4,
            brains: 64,
            animals: 5,
            days: 8.0,
            plant_years: 2.0,
        }
    }
}

/// A brain on trial.
#[derive(Clone, Debug)]
pub struct Candidate {
    pub brain: BrainGene,
    /// How far it stood above the middle of the field, in spreads of the field:
    /// a mean over its rounds in which the last counts most.
    pub standing: f64,
    /// Energy that it won in its last round over the body without a brain, in
    /// days of upkeep.
    pub score: f64,
    pub rounds: u32,
}

impl Candidate {
    fn new(brain: BrainGene) -> Self {
        Self {
            brain,
            standing: 0.0,
            score: 0.0,
            rounds: 0,
        }
    }
}

/// How a round went. Scores count the energy won, in days of upkeep at rest;
/// those that die lose all that they had.
#[derive(Clone, Copy, Debug, Default)]
pub struct Round {
    pub best: f64,
    pub median: f64,
    /// The same body without a brain, which wanders and eats what it finds.
    pub brainless: f64,
    /// Share of the animals of the better half that lived, and of the brainless.
    pub alive: f64,
    pub brainless_alive: f64,
}

struct Ground {
    world: World,
    cells: Vec<CellId>,
}

pub struct Nursery {
    options: NurseryOptions,
    body: AnimalGenome,
    grounds: Vec<Ground>,
    pub candidates: Vec<Candidate>,
    round: u64,
}

/// The plants of a nursery world: two grasses that differ only in scent, of
/// which one is poisonous, and trees.
fn plants(odd: bool) -> [PlantGenome; 3] {
    let grass = |scent: f32, toxin: f32| PlantGenome {
        scent: [scent, 0.0],
        toxin,
        ..PlantGenome::savanna_grass()
    };
    let (left, right) = if odd { (0.0, 0.9) } else { (0.9, 0.0) };
    [grass(-0.8, left), grass(0.8, right), PlantGenome::acacia()]
}

/// A small world for trials, with `plants` in every place that bears them.
pub fn ground(seed: u64, plants: &[PlantGenome], years: f64) -> Result<World, String> {
    let mut config = WorldConfig {
        seed,
        grid_subdivision: 12,
        landscape: Landscape::Noise,
        ..WorldConfig::from_preset(Preset::EarthModern)
    };
    config.animals.mutation_rate = 0.0;
    config.animals.structural_rate = 0.0;
    let finest = config.time.finest_step;
    config.time.coarsest_step =
        StepLevel::for_max_seconds(LONGEST_STEP, finest, StepLevel::new(StepLevel::MAX));
    let mut world = World::with_spin_up(config, 3.0, &mut |_| {})?;
    world.set_climate_mode(StepMode::DailyMean);
    let land: Vec<CellId> = {
        let s = world.state();
        let mild = |c: CellId| s.climate.temperature[c as usize] > 278.0;
        let land = |c: &CellId| !s.terrain.is_ocean(*c) && mild(*c);
        s.grid.cells().filter(land).collect()
    };
    for plant in plants {
        world
            .state_mut()
            .introduce_plants(&land, plant.clone(), 4.0 / plants.len() as f64);
    }
    let year = world.state().calendar().year_length;
    let end = world.state().planet_seconds() + years * year;
    let speed = world.state().time_model().season_speed;
    while world.state().planet_seconds() < end {
        let left = (end - world.state().planet_seconds()) / speed;
        let next = SimTime::from_seconds_ceil(world.state().now().seconds() + left.max(1.0));
        world.run_until(next);
    }
    Ok(world)
}

/// Land that is neither frozen nor scorching and grows something, or only the
/// part of it that is in its `dry` season: it hardly rains, and most of the
/// leaves have withered. Those that are still green quench the thirst of an
/// animal that finds enough of them, as they do a kudu's.
pub fn homes(world: &World, dry: bool) -> Vec<CellId> {
    let s = world.state();
    s.grid
        .cells()
        .filter(|&c| {
            let t = s.climate.temperature[c as usize];
            let [green, withered] = s.vegetation.fodder(c, 1.0);
            let parched = s.climate.precipitation[c as usize] < DRY
                && green < STILL_GREEN * (green + withered);
            !s.terrain.is_ocean(c)
                && (280.0..306.0).contains(&t)
                && green + withered > 0.02
                && (parched || !dry)
        })
        .collect()
}

/// What a body is worth: the energy in it and in its young, and what its gut
/// still holds, less if thirst has begun to weaken it.
fn worth(a: &Animal, g: &AnimalGenome) -> f64 {
    let phys = Physiology::new(g, a.lean, a.fat, Medium::Land, 1.0);
    let gut =
        |k: usize| a.gut[k] * phys.absorption[k] * dirtbox_organism::animal::body::ENERGY_PER_C[k];
    let digests: f64 = (0..a.gut.len()).map(gut).sum();
    let strong = (a.water_left(g) / FULL_STRENGTH).clamp(0.0, 1.0);
    (a.energy() + digests) * strong + a.ledger.offspring
}

/// How each of the `genomes` does in a trial of `days`, with `each` animals of
/// it: the mean score, and the share that lived.
pub fn trial(
    world: &mut World,
    cells: &[CellId],
    genomes: &[AnimalGenome],
    each: usize,
    days: f64,
    seed: u64,
) -> Vec<(f64, f64)> {
    let params = AnimalParams {
        mutation_rate: 0.0,
        structural_rate: 0.0,
        ..AnimalParams::default()
    };
    let state = world.state_mut();
    let mut animals = Animals::new(params, seed);
    let mut rng = Rng::stream(seed, BREEDS, 1, 0);
    // The same homes for all.
    let mine: Vec<CellId> = (0..each)
        .map(|_| cells[rng.below(cells.len() as u64) as usize])
        .collect();
    for g in genomes {
        state.release(&mut animals, &mine, g.clone(), each, SimTime::ZERO);
    }
    // Founders are numbered from 1 in the order in which they came.
    let whose = |a: &Animal| ((a.serial - 1) / each as u64) as usize;
    let founders = (genomes.len() * each) as u64;
    let start: Vec<f64> = animals
        .animals()
        .iter()
        .map(|a| worth(a, &genomes[whose(a)]))
        .collect();
    let end = days * 86_400.0;
    let mut lived = vec![0usize; founders as usize];
    for k in 1..=COUNTS {
        let until = SimTime::from_seconds_ceil(end * k as f64 / COUNTS as f64);
        state.step_apart(&mut animals, until);
        for a in animals.animals().iter().filter(|a| a.serial <= founders) {
            lived[a.serial as usize - 1] = k;
        }
    }
    let mut now = vec![None; founders as usize];
    for a in animals.animals().iter().filter(|a| a.serial <= founders) {
        now[a.serial as usize - 1] = Some(worth(a, &genomes[whose(a)]));
    }
    genomes
        .iter()
        .enumerate()
        .map(|(k, g)| {
            let lean = g.maturity as f64 * g.adult_lean();
            let day = Physiology::new(g, lean, 0.0, Medium::Land, 1.0).resting * 86_400.0;
            let (mut score, mut alive) = (0.0, 0.0);
            for i in k * each..(k + 1) * each {
                score += match now[i] {
                    Some(worth) => {
                        alive += 1.0;
                        worth - start[i]
                    }
                    // Dying late is a little better than dying soon.
                    None => -start[i] * (2.0 - lived[i] as f64 / COUNTS as f64),
                } / day;
            }
            (score / each as f64, alive / each as f64)
        })
        .collect()
}

impl Nursery {
    /// Prepares the worlds and the first brains: `start` and its mutants, if
    /// given, or brains wired at random.
    pub fn new(
        body: AnimalGenome,
        start: Option<BrainGene>,
        options: NurseryOptions,
    ) -> Result<Self, String> {
        let grounds: Result<Vec<Ground>, String> = (0..options.worlds)
            .into_par_iter()
            .map(|k| {
                let seed = options.seed.wrapping_mul(1000) + k as u64;
                let world = ground(seed, &plants(k % 2 == 1), options.plant_years)?;
                // Half of them are lands where water has to be looked for.
                let cells = homes(&world, k % 4 >= 2);
                if cells.is_empty() {
                    return Err(format!(
                        "no fit homes in nursery world {seed}; try another seed"
                    ));
                }
                Ok(Ground { world, cells })
            })
            .collect();
        let mut rng = Rng::stream(options.seed, BREEDS, 0, 0);
        let candidates = (0..options.brains)
            .map(|k| {
                Candidate::new(match &start {
                    Some(b) if k == 0 => b.clone(),
                    Some(b) if k % 2 == 0 => young(b, &mut rng),
                    // Fresh blood.
                    Some(b) => b.crossed(&BrainGene::random(&mut rng, FIRST_SYNAPSES), &mut rng),
                    None => BrainGene::random(&mut rng, FIRST_SYNAPSES),
                })
            })
            .collect();
        Ok(Self {
            options,
            body: AnimalGenome {
                brain: BrainGene::default(),
                ..body
            },
            grounds: grounds?,
            candidates,
            round: 0,
        })
    }

    pub fn homes(&self) -> usize {
        self.grounds.iter().map(|g| g.cells.len()).sum()
    }

    /// Tries every brain, and breeds the next ones from the best.
    pub fn round(&mut self) -> Round {
        let mut rng = Rng::stream(self.options.seed, BREEDS, 2, self.round);
        if self.round > 0 {
            let kept = (KEPT * self.options.brains as f64).ceil() as usize;
            self.candidates.truncate(kept.max(1));
            while self.candidates.len() < self.options.brains {
                // The better of two drawn at random has young, now and then with
                // a third.
                let draw = |rng: &mut Rng| rng.below(kept as u64) as usize;
                let parent = &self.candidates[draw(&mut rng).min(draw(&mut rng))].brain;
                let brain = if rng.chance(MIXED) {
                    let other = &self.candidates[draw(&mut rng)].brain;
                    young(&parent.crossed(other, &mut rng), &mut rng)
                } else {
                    young(parent, &mut rng)
                };
                self.candidates.push(Candidate::new(brain));
            }
        }
        // The body without a brain comes along as a measure.
        let mut genomes = vec![self.body.clone()];
        genomes.extend(self.candidates.iter().map(|c| AnimalGenome {
            brain: c.brain.clone(),
            ..self.body.clone()
        }));
        let (each, days) = (self.options.animals, self.options.days);
        let seed = self.options.seed.wrapping_mul(7919) + self.round;
        let results: Vec<Vec<(f64, f64)>> = self
            .grounds
            .par_iter_mut()
            .map(|g| trial(&mut g.world, &g.cells, &genomes, each, days, seed))
            .collect();
        let n = results.len() as f64;
        let mean = |k: usize| {
            let sum = results
                .iter()
                .fold((0.0, 0.0), |s, r| (s.0 + r[k].0, s.1 + r[k].1));
            (sum.0 / n, sum.1 / n)
        };
        let (brainless, brainless_alive) = mean(0);
        // Homes are good in one round and bad in the next, so brains are measured
        // against the field that they ran with.
        let runs: Vec<(f64, f64)> = (1..genomes.len()).map(mean).collect();
        let mut field: Vec<f64> = runs.iter().map(|r| r.0).collect();
        field.sort_by(f64::total_cmp);
        let part = |share: f64| field[((field.len() - 1) as f64 * share) as usize];
        let (middle, spread) = (part(0.5), (part(0.75) - part(0.25)).max(1e-6));
        let mut ranked: Vec<(Candidate, f64)> = std::mem::take(&mut self.candidates)
            .into_iter()
            .zip(runs)
            .map(|(mut c, (score, alive))| {
                let standing = ((score - middle) / spread).clamp(-FAR, FAR);
                let counts = f64::max(1.0 / (c.rounds + 1) as f64, NEWS);
                c.standing += (standing - c.standing) * counts;
                c.score = score - brainless;
                c.rounds += 1;
                (c, alive)
            })
            .collect();
        ranked.sort_by(|a, b| b.0.standing.total_cmp(&a.0.standing));
        let half = ranked.len().div_ceil(2);
        let report = Round {
            best: ranked[0].0.score,
            median: middle - brainless,
            brainless,
            alive: ranked[..half].iter().map(|r| r.1).sum::<f64>() / half as f64,
            brainless_alive,
        };
        self.candidates = ranked.into_iter().map(|r| r.0).collect();
        self.round += 1;
        report
    }

    /// The brain that has done best over several rounds.
    pub fn best(&self) -> &Candidate {
        let proven = self.candidates.iter().find(|c| c.rounds >= PROVEN);
        proven.unwrap_or(&self.candidates[0])
    }
}

fn young(parent: &BrainGene, rng: &mut Rng) -> BrainGene {
    let mut brain = parent.clone();
    brain.mutate(rng, false);
    if rng.chance(REWIRED) {
        brain.mutate(rng, true);
    }
    brain
}
