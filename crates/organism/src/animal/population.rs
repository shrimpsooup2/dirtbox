//! The animal population on the living surface (design §12.4). Every animal
//! is an individual with a real body living on the sim clock. Its effect on
//! the plants, microbes and soil around it is scaled up to the many real
//! animals it stands for, so that grazing pressure stays in proportion to how
//! fast food grows (decision 16).

use dirtbox_chemistry::metabolism::{N_PER_C, NIT, P_PER_C, PHOS};
use dirtbox_chemistry::{AtmosphereChange, Biosphere, Module, StrainId};
use dirtbox_climate::Climate;
use dirtbox_core::lineage::{Lineage, LineageId, Lineages};
use dirtbox_core::time::QUANTUM_SECONDS;
use dirtbox_core::{Rng, StepLevel, Vec3};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{PlanetParams, Terrain};

use super::body::{COMPONENTS, FoodKind, Medium, PROTEIN, PROTEIN_C_PER_N, Physiology};
use super::genome::AnimalGenome;
use super::individual::{Animal, Brood, Conditions, Death};
use crate::growth::P_PER_N;
use crate::vegetation::Vegetation;

const ANIMAL_DOMAIN: u64 = 0xA41A;
const INTRODUCE_DOMAIN: u64 = 0x1A7D;
/// Energy-equivalence density of animals (Damuth 1981): ~50 per km² for a
/// 1 kg mammal burning ~3.4 W, inversely with each one's upkeep. Used only to
/// size the living surface to the budget; ecology sets the real numbers.
const DAMUTH: f64 = 50e-6 * 3.4;
/// Share of the budget the first animals' habitat is sized to hold at
/// typical densities (room to grow).
const BUDGET_SHARE: f64 = 0.5;
/// A body moves at this share of its top aerobic speed while foraging.
const CRUISE: f64 = 0.3;
/// Random turning, rad per √s at `turning` = 1 (a correlated random walk).
const TURN_RATE: f64 = 0.3;
/// A body crossing into the other medium (land to water or back) is held at
/// the shore unless it moves at least this share as fast there.
const SHORE: f64 = 0.5;

#[derive(Clone, Debug, PartialEq)]
pub struct AnimalParams {
    /// Number of animals the hardware is sized for (design §12.5); sets the
    /// living surface's scale when it isn't given.
    pub budget: usize,
    /// Living-surface scale s (living radius = s × planet radius). `None`:
    /// chosen from the budget when animals first arrive.
    pub living_scale: Option<f64>,
    /// Chance that a newborn carries a point mutation, and a structural one
    /// (a part duplicated, lost or added), before the player's multipliers.
    pub mutation_rate: f64,
    pub structural_rate: f64,
}

impl Default for AnimalParams {
    fn default() -> Self {
        Self {
            budget: 20_000,
            living_scale: None,
            mutation_rate: 0.1,
            structural_rate: 0.01,
        }
    }
}

/// What the population sees of the world in one step.
pub struct AnimalContext<'a> {
    pub grid: &'a GeodesicGrid,
    pub terrain: &'a Terrain,
    pub climate: &'a Climate,
    pub planet: &'a PlanetParams,
    /// Sim time now, quanta.
    pub now: u64,
    /// Planet time now, s.
    pub planet_seconds: f64,
    /// Seconds of plant life (producers and litter) and of microbial life
    /// that pass per sim second.
    pub plant_rate: f64,
    pub microbe_rate: f64,
    pub finest: StepLevel,
    pub coarsest: StepLevel,
    pub mutation_multiplier: f64,
    pub structural_multiplier: f64,
}

/// Running totals since the world began.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AnimalTotals {
    pub births: u64,
    pub starved: u64,
    pub aged: u64,
    /// Food eaten by the simulated animals themselves, by `FoodKind`, mol C.
    pub eaten: [f64; 3],
    /// Food taken from the world by all the animals they stand for, mol C.
    pub removed: [f64; 3],
}

/// A snapshot of the population.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AnimalStats {
    pub count: usize,
    pub adults: usize,
    pub lineages: usize,
    pub on_land: usize,
    pub in_water: usize,
    /// Carbon in bodies, mol C, and their total mass, kg.
    pub carbon: f64,
    pub mass: f64,
    pub mean_mass: f64,
    pub largest: f64,
    pub oldest_generation: u32,
}

pub struct Animals {
    pub params: AnimalParams,
    seed: u64,
    registry: Lineages<AnimalGenome>,
    animals: Vec<Animal>,
    next_serial: u64,
    /// Living-surface scale in use (0 until animals first arrive).
    scale: f64,
    totals: AnimalTotals,
}

/// One newborn waiting to join the population.
struct Newborn {
    parent: usize,
    brood: Brood,
    mutant: Option<AnimalGenome>,
    heading: Vec3,
    fate: f64,
}

fn medium(terrain: &Terrain, cell: CellId) -> Medium {
    if terrain.is_ocean(cell) {
        Medium::Water
    } else {
        Medium::Land
    }
}

fn surroundings(climate: &Climate, terrain: &Terrain, cell: CellId) -> f64 {
    let t = climate.temperature[cell as usize];
    if terrain.is_ocean(cell) {
        t.max(271.4)
    } else {
        t
    }
}

/// Moves `angle` radians along a great circle from `p` heading `h`.
fn travel(p: Vec3, h: Vec3, angle: f64) -> (Vec3, Vec3) {
    let (s, c) = angle.sin_cos();
    let p2 = (p * c + h * s).normalized();
    let h2 = h * c - p * s;
    let h2 = (h2 - p2 * p2.dot(h2)).normalized();
    (p2, h2)
}

/// Turns heading `h` at `p` by `angle` radians.
fn turn(p: Vec3, h: Vec3, angle: f64) -> Vec3 {
    let (s, c) = angle.sin_cos();
    let h2 = h * c + p.cross(h) * s;
    (h2 - p * p.dot(h2)).normalized()
}

fn random_heading(p: Vec3, rng: &mut Rng) -> Vec3 {
    let (e, n) = dirtbox_grid::east_north_at(p);
    let a = rng.f64() * std::f64::consts::TAU;
    (e * a.cos() + n * a.sin()).normalized()
}

impl Animals {
    pub fn new(params: AnimalParams, seed: u64) -> Self {
        Self {
            params,
            seed,
            registry: Lineages::default(),
            animals: Vec::new(),
            next_serial: 0,
            scale: 0.0,
            totals: AnimalTotals::default(),
        }
    }

    pub fn registry(&self) -> &Lineages<AnimalGenome> {
        &self.registry
    }

    pub fn lineage(&self, id: LineageId) -> Option<&Lineage<AnimalGenome>> {
        self.registry.get(id)
    }

    pub fn animals(&self) -> &[Animal] {
        &self.animals
    }

    pub fn len(&self) -> usize {
        self.animals.len()
    }

    pub fn is_empty(&self) -> bool {
        self.animals.is_empty()
    }

    /// Living-surface scale s in use (0 before any animal has lived).
    pub fn living_scale(&self) -> f64 {
        self.scale
    }

    pub fn totals(&self) -> &AnimalTotals {
        &self.totals
    }

    /// Carbon in living bodies, mol C (the animals they stand for keep none:
    /// what they eat passes straight through to the air and the soil).
    pub fn carbon_inventory(&self) -> f64 {
        self.animals.iter().map(Animal::carbon).sum()
    }

    pub fn nitrogen_inventory(&self) -> f64 {
        self.animals.iter().map(Animal::nitrogen).sum()
    }

    /// The finest step level anyone is on (the population's cadence).
    pub fn finest_level(&self) -> Option<u8> {
        self.animals.iter().map(|a| a.level).min()
    }

    /// The animals in one cell.
    pub fn in_cell(&self, cell: CellId) -> impl Iterator<Item = &Animal> {
        self.animals.iter().filter(move |a| a.cell == cell)
    }

    pub fn stats(&self) -> AnimalStats {
        let mut s = AnimalStats {
            count: self.animals.len(),
            lineages: self.registry.len(),
            ..AnimalStats::default()
        };
        for a in &self.animals {
            let g = self.registry.genome(a.lineage);
            if a.lean >= g.maturity as f64 * g.adult_lean() {
                s.adults += 1;
            }
            s.carbon += a.carbon();
            let m = a.mass();
            s.mass += m;
            s.largest = s.largest.max(m);
            s.oldest_generation = s.oldest_generation.max(a.generation);
        }
        if s.count > 0 {
            s.mean_mass = s.mass / s.count as f64;
        }
        s
    }

    /// Sets the living-surface scale from the parameters or the budget (the
    /// first time animals arrive).
    fn ensure_scale(&mut self, ctx: &AnimalContext, genome: &AnimalGenome, cell: CellId) {
        if self.scale > 0.0 {
            return;
        }
        self.scale = match self.params.living_scale {
            Some(s) => s,
            None => {
                let geo = ctx.climate.geometry();
                let m = medium(ctx.terrain, cell);
                let habitat: f64 = ctx
                    .grid
                    .cells()
                    .filter(|&c| medium(ctx.terrain, c) == m)
                    .map(|c| geo.area[c as usize])
                    .sum();
                let lean = genome.adult_lean();
                let phys = Physiology::new(
                    genome,
                    lean,
                    genome.fat_capacity(lean),
                    m,
                    ctx.planet.relative_gravity(),
                );
                let density = DAMUTH / phys.resting.max(1e-12);
                (BUDGET_SHARE * self.params.budget as f64 / (density * habitat).max(1e-30)).sqrt()
            }
        }
        .clamp(1e-9, 1.0);
    }

    /// Puts `count` young adults of a new lineage at random spots in `cells`
    /// (the player's seeding tool, and tests). Their bodies' carbon and
    /// nitrogen come from the air. Returns the lineage and the change to the
    /// atmosphere.
    pub fn introduce(
        &mut self,
        ctx: &AnimalContext,
        cells: &[CellId],
        genome: AnimalGenome,
        count: usize,
    ) -> (LineageId, AtmosphereChange) {
        let mut change = AtmosphereChange::default();
        if cells.is_empty() || count == 0 {
            return (EMPTY_LINEAGE, change);
        }
        self.ensure_scale(ctx, &genome, cells[0]);
        let lean = (genome.maturity as f64 * genome.adult_lean()).max(genome.offspring_lean());
        let body = Brood {
            count: 1,
            lean,
            glycogen: super::body::GLYCOGEN_PER_KG * lean,
            fat: 0.5 * genome.fat_capacity(lean),
        };
        let level = ctx.coarsest;
        let q = level.quanta();
        let id = self.registry.insert(genome, None, ctx.planet_seconds);
        let mut rng = Rng::stream(self.seed, INTRODUCE_DOMAIN, self.next_serial, ctx.now);
        for i in 0..count {
            let cell = cells[i % cells.len()];
            let centre = ctx.grid.position(cell);
            let (e, n) = ctx.grid.east_north(cell);
            let radius = (ctx.grid.area(cell) / std::f64::consts::PI).sqrt();
            let r = 0.5 * radius * rng.f64().sqrt();
            let a = rng.f64() * std::f64::consts::TAU;
            let p = (centre + (e * a.cos() + n * a.sin()) * r.tan()).normalized();
            let here = ctx.grid.locate_from(cell, p);
            let heading = random_heading(p, &mut rng);
            let fate = -(1.0 - rng.f64()).ln();
            self.next_serial += 1;
            let mut animal = Animal::born(
                self.next_serial,
                id,
                0,
                p,
                heading,
                here,
                body,
                fate,
                surroundings(ctx.climate, ctx.terrain, here),
                ctx.now,
            );
            animal.level = level.level();
            animal.next = (ctx.now / q + 1) * q;
            change.co2 -= animal.carbon();
            change.n2 -= 0.5 * animal.nitrogen();
            self.animals.push(animal);
        }
        self.census();
        (id, change)
    }

    /// Steps every animal due at `ctx.now`: moving, eating, metabolism,
    /// birth and death. Returns the change to the atmosphere.
    pub fn step(
        &mut self,
        ctx: &AnimalContext,
        vegetation: &mut Vegetation,
        life: &mut Biosphere,
    ) -> AtmosphereChange {
        let mut change = AtmosphereChange::default();
        if self.animals.is_empty() {
            return change;
        }
        let w = Stepper::new(ctx, self.scale, life.params.mixed_layer);
        let mut newborns: Vec<Newborn> = Vec::new();
        let mut dead = vec![false; self.animals.len()];
        let mut deaths = 0;
        #[allow(clippy::needless_range_loop)]
        for i in 0..self.animals.len() {
            if self.animals[i].next > ctx.now {
                continue;
            }
            let a = &mut self.animals[i];
            let g = self.registry.genome(a.lineage);
            let mut rng = Rng::stream(self.seed, ANIMAL_DOMAIN, a.serial, ctx.now);
            let out = w.step_one(
                a,
                g,
                &mut rng,
                vegetation,
                life,
                &mut change,
                &mut self.totals,
            );
            if let Some(brood) = out.birth {
                for young in brood.young() {
                    let mutant = if rng
                        .chance((self.params.mutation_rate * ctx.mutation_multiplier).min(1.0))
                    {
                        Some(g.mutant(&mut rng, false))
                    } else if rng
                        .chance((self.params.structural_rate * ctx.structural_multiplier).min(1.0))
                    {
                        Some(g.mutant(&mut rng, true))
                    } else {
                        None
                    };
                    newborns.push(Newborn {
                        parent: i,
                        brood: young,
                        mutant,
                        heading: random_heading(a.position, &mut rng),
                        fate: -(1.0 - rng.f64()).ln(),
                    });
                }
            }
            if let Some(cause) = out.death {
                // The body returns to the soil where it fell.
                let area = w.geo_area(a.cell);
                vegetation.add_litter(a.cell, a.carbon() / area, a.nitrogen() / area);
                match cause {
                    Death::Starved => self.totals.starved += 1,
                    Death::Aged => self.totals.aged += 1,
                }
                dead[i] = true;
                deaths += 1;
            }
        }
        let births = newborns.len();
        for nb in newborns {
            let parent = &self.animals[nb.parent];
            let lineage = match nb.mutant {
                Some(genome) => {
                    let serial = self.registry.get(parent.lineage).map(|l| l.serial);
                    self.registry.insert(genome, serial, ctx.planet_seconds)
                }
                None => parent.lineage,
            };
            self.next_serial += 1;
            let mut young = Animal::born(
                self.next_serial,
                lineage,
                parent.generation + 1,
                parent.position,
                nb.heading,
                parent.cell,
                nb.brood,
                nb.fate,
                parent.temperature,
                ctx.now,
            );
            young.level = parent.level;
            young.next = parent.next;
            self.animals.push(young);
            dead.push(false);
        }
        self.totals.births += births as u64;
        if deaths > 0 {
            let mut k = 0;
            self.animals.retain(|_| {
                k += 1;
                !dead[k - 1]
            });
        }
        if deaths > 0 || births > 0 {
            self.census();
        }
        change
    }

    /// Updates each lineage's numbers and frees those with no one left.
    fn census(&mut self) {
        let mut totals = vec![(0.0, 0u32); self.registry.capacity()];
        for a in &self.animals {
            let t = &mut totals[a.lineage as usize];
            t.0 += a.carbon();
            t.1 += 1;
        }
        self.registry.census(&totals);
    }

    pub fn hash_words(&self, write: &mut dyn FnMut(u64)) {
        write(self.scale.to_bits());
        write(self.next_serial);
        write(self.totals.births);
        write(self.totals.starved);
        write(self.totals.aged);
        for a in &self.animals {
            write(a.serial);
            write(a.lineage as u64);
            write(a.cell as u64);
            write(a.level as u64);
            write(a.last);
            write(a.next);
            for v in [
                a.position.x,
                a.position.y,
                a.position.z,
                a.heading.x,
                a.heading.y,
                a.heading.z,
                a.lean,
                a.peak_lean,
                a.fat,
                a.glycogen,
                a.amino,
                a.brood.lean,
                a.brood.glycogen,
                a.brood.fat,
                a.age,
                a.damage,
                a.hazard,
                a.temperature,
            ] {
                write(v.to_bits());
            }
            for v in a.gut {
                write(v.to_bits());
            }
        }
        write(self.registry.total_ever());
    }
}

/// Marks "no lineage" (nothing was introduced).
pub const EMPTY_LINEAGE: LineageId = dirtbox_core::lineage::EMPTY;

/// What one animal's step did that the population must handle.
struct Outcome {
    birth: Option<Brood>,
    death: Option<Death>,
}

/// Per-step constants shared by every animal.
struct Stepper<'a> {
    ctx: &'a AnimalContext<'a>,
    gravity: f64,
    /// Living radius, m.
    radius: f64,
    scale: f64,
    /// How many times its own intake each animal's eating removes from the
    /// world: the real animals it stands for (1/s²) times how much faster
    /// their food lives than the sim clock.
    plant_impact: f64,
    microbe_impact: f64,
    /// Depth plankton is mixed through, m.
    mixed: f64,
}

impl<'a> Stepper<'a> {
    fn new(ctx: &'a AnimalContext<'a>, scale: f64, mixed: f64) -> Self {
        let s2 = scale * scale;
        Self {
            ctx,
            gravity: ctx.planet.relative_gravity(),
            radius: ctx.planet.body.radius() * scale,
            scale,
            // Guard: an animal always takes at least what it eats itself.
            plant_impact: (ctx.plant_rate / s2).max(1.0),
            microbe_impact: (ctx.microbe_rate / s2).max(1.0),
            mixed,
        }
    }

    fn geo_area(&self, cell: CellId) -> f64 {
        self.ctx.climate.geometry().area[cell as usize]
    }

    #[allow(clippy::too_many_arguments)]
    fn step_one(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        rng: &mut Rng,
        vegetation: &mut Vegetation,
        life: &mut Biosphere,
        change: &mut AtmosphereChange,
        totals: &mut AnimalTotals,
    ) -> Outcome {
        let ctx = self.ctx;
        let dt = (ctx.now - a.last) as f64 * QUANTUM_SECONDS;
        a.last = ctx.now;
        let here = medium(ctx.terrain, a.cell);
        let phys = Physiology::new(g, a.lean, a.fat, here, self.gravity);
        let pace = if g.endothermy >= 0.5 {
            1.0
        } else {
            Physiology::thermal_factor(g, a.temperature)
        };
        let speed = g.activity as f64 * CRUISE * phys.top_speed * pace;

        // Move: a correlated random walk until brains steer (Phase 5).
        a.heading = turn(
            a.position,
            a.heading,
            rng.normal() * g.turning as f64 * TURN_RATE * dt.sqrt(),
        );
        let moved = speed * dt;
        if moved > 0.0 {
            let (p, h) = travel(a.position, a.heading, moved / self.radius);
            let cell = ctx.grid.locate_from(a.cell, p);
            let there = medium(ctx.terrain, cell);
            let held = there != here
                && Physiology::new(g, a.lean, a.fat, there, self.gravity).top_speed
                    < SHORE * phys.top_speed;
            if held {
                a.heading = -a.heading;
            } else {
                a.position = p;
                a.heading = h;
                a.cell = cell;
            }
        }

        if dt > 0.0 && !a.sated(&phys) {
            self.feed(a, &phys, speed, dt, vegetation, life, change, totals);
        }

        let cell = a.cell;
        let area = self.geo_area(cell);
        let f = a.metabolise(
            g,
            &phys,
            &Conditions {
                dt,
                surroundings: surroundings(ctx.climate, ctx.terrain, cell),
                moved,
            },
        );
        change.co2 += f.co2;
        vegetation.add_litter(cell, f.faeces_c / area, f.faeces_n / area);
        let pool = &mut life.pools_mut()[cell as usize];
        pool[NIT] += f.excreted_n / area;
        pool[PHOS] += f.excreted_n * P_PER_N / area;

        // Next step: fine enough to notice leaving the cell (where food and
        // footing change), coarse otherwise.
        let living_cell = (self.geo_area(cell) / std::f64::consts::PI).sqrt() * self.scale;
        let off = a
            .position
            .dot(ctx.grid.position(cell))
            .clamp(-1.0, 1.0)
            .acos()
            * self.radius;
        let margin = (living_cell - off).max(0.1 * living_cell);
        let dt_max = (0.5 * margin / speed.max(1e-12)).min(phys.transit / 10.0);
        let level = StepLevel::for_max_seconds(dt_max, ctx.finest, ctx.coarsest);
        let q = level.quanta();
        a.level = level.level();
        a.next = (ctx.now / q + 1) * q;
        Outcome {
            birth: f.birth,
            death: f.death,
        }
    }

    /// Eats: food found while searching and handled at the mouth's pace
    /// (Holling type II), up to what the gut has room for.
    #[allow(clippy::too_many_arguments)]
    fn feed(
        &self,
        a: &mut Animal,
        phys: &Physiology,
        speed: f64,
        dt: f64,
        vegetation: &mut Vegetation,
        life: &mut Biosphere,
        change: &mut AtmosphereChange,
        totals: &mut AnimalTotals,
    ) {
        let cell = a.cell;
        let area = self.geo_area(cell);
        let ocean = self.ctx.terrain.is_ocean(cell);
        let room = (phys.gut_capacity - a.gut.iter().sum::<f64>()).max(0.0);
        if room <= 0.0 {
            return;
        }
        // Food on offer, mol C m⁻².
        let offered = [
            vegetation.reachable_leaves(cell, phys.reach),
            if ocean {
                0.0
            } else {
                vegetation.litter(cell).0
            },
            within_reach(life, cell, ocean).map(|s| s.1).sum(),
        ];
        // Biting: the area swept while searching (and by reaching about);
        // crusts on land, but not plankton, can be scraped up.
        let sweep = 2.0 * phys.reach * (speed + phys.reach / 10.0);
        let found = [
            sweep * offered[0],
            sweep * offered[1],
            if ocean { 0.0 } else { sweep * offered[2] },
        ];
        let total: f64 = found.iter().sum();
        let bitten = if phys.bite_rate > 0.0 && total > 0.0 {
            total / (1.0 + total / phys.bite_rate)
        } else {
            0.0
        };
        let mut rate = found.map(|x| if total > 0.0 { bitten * x / total } else { 0.0 });
        // Filtering plankton from the mixed water.
        if ocean {
            rate[FoodKind::Microbes.index()] += phys.clearance * offered[2] / self.mixed;
        }
        let want: f64 = rate.iter().sum::<f64>() * dt;
        if want <= 0.0 {
            return;
        }
        let fill = (room / want).min(1.0);
        for kind in FoodKind::ALL {
            let k = kind.index();
            let mut intake = rate[k] * dt * fill;
            if intake <= 0.0 {
                continue;
            }
            let impact = match kind {
                FoodKind::Microbes => self.microbe_impact,
                _ => self.plant_impact,
            };
            let mut removal = intake * impact / area;
            if removal > offered[k] {
                // Guard: the many can't eat more than there is.
                intake *= offered[k] / removal;
                removal = offered[k];
            }
            let (c, mut n) = match kind {
                FoodKind::Leaves => vegetation.graze(cell, phys.reach, removal),
                FoodKind::Litter => vegetation.take_litter(cell, removal),
                FoodKind::Microbes => take_microbes(life, cell, ocean, removal),
            };
            if c <= 0.0 {
                continue;
            }
            // Protein holds at most 95% of food carbon; any nitrogen beyond
            // that is released to the soil as it is chewed.
            let n_cap = 0.95 / PROTEIN_C_PER_N * c;
            if n > n_cap {
                let pool = &mut life.pools_mut()[cell as usize];
                pool[NIT] += n - n_cap;
                pool[PHOS] += (n - n_cap) * P_PER_N;
                n = n_cap;
            }
            let n_per_c = n / c;
            let taken = c * area;
            let intake = intake.min(taken);
            a.eat(kind, intake, n_per_c);
            totals.eaten[k] += intake;
            totals.removed[k] += taken;

            // The animals this one stands for digest the rest at once: what
            // they absorb is breathed out, and its nitrogen excreted; the rest
            // is dung.
            let rest = taken - intake;
            let comp = kind.composition(n_per_c);
            let absorbed_c: f64 = (0..COMPONENTS)
                .map(|j| comp[j] * phys.absorption[j])
                .sum::<f64>()
                * rest;
            let absorbed_n = comp[PROTEIN] * phys.absorption[PROTEIN] * rest / PROTEIN_C_PER_N;
            change.co2 += absorbed_c;
            let pool = &mut life.pools_mut()[cell as usize];
            pool[NIT] += absorbed_n / area;
            pool[PHOS] += absorbed_n * P_PER_N / area;
            vegetation.add_litter(
                cell,
                (rest - absorbed_c) / area,
                (rest * n_per_c - absorbed_n) / area,
            );
        }
    }
}

/// The microbes of a cell that animals can get at, with their biomass, mol C
/// m⁻²: all the plankton of the sea, but on land only what lives on light and
/// so grows on top of the ground. The others are inside the soil.
fn within_reach(
    life: &Biosphere,
    cell: CellId,
    ocean: bool,
) -> impl Iterator<Item = (StrainId, f64)> + '_ {
    let on_top = move |id: StrainId| {
        life.strain(id).is_some_and(|s| {
            s.genome.has(Module::OxygenicPhotosynthesis)
                || s.genome.has(Module::AnoxygenicPhotosynthesis)
        })
    };
    let strains = life.strains_in(cell).into_iter();
    strains.filter(move |s| ocean || on_top(s.0))
}

/// Eats `amount` mol C m⁻² of the microbes within reach, from each strain in
/// proportion. Returns (mol C m⁻², mol N m⁻²) taken into the gut. Microbes
/// carry a little more nitrogen per phosphorus than animal tissue; the
/// difference goes to the water or soil as it is eaten, so that both stay
/// exact.
fn take_microbes(life: &mut Biosphere, cell: CellId, ocean: bool, amount: f64) -> (f64, f64) {
    let strains: Vec<_> = within_reach(life, cell, ocean).collect();
    let total: f64 = strains.iter().map(|s| s.1).sum();
    if total <= 0.0 || amount <= 0.0 {
        return (0.0, 0.0);
    }
    let share = (amount / total).min(1.0);
    let mut c = 0.0;
    for (id, b) in strains {
        c += life.take_biomass(cell, id, b * share);
    }
    let n = c * P_PER_C / P_PER_N;
    let pool = &mut life.pools_mut()[cell as usize];
    pool[NIT] += c * N_PER_C - n;
    (c, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn walking_stays_on_the_sphere_and_turning_keeps_headings_tangent() {
        let mut p = Vec3::new(0.0, 0.0, 1.0);
        let mut h = Vec3::new(1.0, 0.0, 0.0);
        let mut rng = Rng::from_seed(3);
        for _ in 0..10_000 {
            h = turn(p, h, rng.normal() * 0.3);
            let (p2, h2) = travel(p, h, 0.01);
            p = p2;
            h = h2;
            assert!((p.length() - 1.0).abs() < 1e-9);
            assert!((h.length() - 1.0).abs() < 1e-9);
            assert!(p.dot(h).abs() < 1e-9);
        }
        // A straight walk of 2π comes back to the start.
        let (mut p, mut h) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        for _ in 0..1000 {
            (p, h) = travel(p, h, std::f64::consts::TAU / 1000.0);
        }
        assert!((p - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-9);
    }
}
