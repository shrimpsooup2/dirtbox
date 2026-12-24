//! The animal population on the living surface (design §12.4). Every animal
//! is an individual with a real body living on the sim clock. Its effect on
//! the plants, microbes and soil around it is scaled up to the many real
//! animals it stands for, so that grazing pressure stays in proportion to how
//! fast food grows (decision 16).

use dirtbox_chemistry::{AtmosphereChange, Biosphere};
use dirtbox_climate::Climate;
use dirtbox_core::lineage::{Lineage, LineageId, Lineages};
use dirtbox_core::{Rng, StepLevel, Vec3};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{PlanetParams, Terrain};

use super::body::{BODY_TEMPERATURE, Medium, Physiology};
use super::genome::AnimalGenome;
use super::individual::{Animal, Brood, Death};
use super::step::{Stepper, World};
use super::surface::{Relief, stand};
use crate::places::Site;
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
/// Spots looked at for one where an animal can be set down.
const SPOTS: usize = 30;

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
    /// Whether each animal stands for itself alone, and not for the many real
    /// ones that the living surface has no room for.
    pub alone: bool,
}

/// Running totals since the world began.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AnimalTotals {
    pub births: u64,
    pub starved: u64,
    pub aged: u64,
    pub dried: u64,
    pub overheated: u64,
    pub suffocated: u64,
    pub chilled: u64,
    pub poisoned: u64,
    /// Rivers crossed.
    pub crossings: u64,
    /// Water drunk by the simulated animals themselves, kg.
    pub drunk: f64,
    /// Food eaten by the simulated animals themselves, by `FoodKind`, mol C.
    pub eaten: [f64; 3],
    /// Poison in it, as mol C of the most poisonous leaves.
    pub poison: f64,
    /// Food taken from the world by all the animals they stand for, mol C.
    pub removed: [f64; 3],
}

impl AnimalTotals {
    /// How many have died, and of what.
    pub fn deaths(&self) -> [(Death, u64); 7] {
        [
            (Death::Starved, self.starved),
            (Death::Dried, self.dried),
            (Death::Overheated, self.overheated),
            (Death::Chilled, self.chilled),
            (Death::Suffocated, self.suffocated),
            (Death::Poisoned, self.poisoned),
            (Death::Aged, self.aged),
        ]
    }
}

/// A snapshot of the population.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AnimalStats {
    pub count: usize,
    pub adults: usize,
    pub lineages: usize,
    pub on_land: usize,
    pub in_water: usize,
    /// How many have shut down to wait for water.
    pub dormant: usize,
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
    /// Where the hollows of the living surface are, where its plants stand
    /// thickest and which prevails where, once animals live on it.
    ground: Option<[Relief; 3]>,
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

pub(super) fn surroundings(climate: &Climate, terrain: &Terrain, cell: CellId) -> f64 {
    let t = climate.temperature[cell as usize];
    if terrain.is_ocean(cell) {
        t.max(271.4)
    } else {
        t
    }
}

/// Temperature of a body that starts out in surroundings of `temperature` K.
fn warmth(warm_blooded: bool, temperature: f64) -> f64 {
    if warm_blooded {
        BODY_TEMPERATURE
    } else {
        temperature
    }
}

/// Moves `angle` radians along a great circle from `p` heading `h`.
pub(super) fn travel(p: Vec3, h: Vec3, angle: f64) -> (Vec3, Vec3) {
    let (s, c) = angle.sin_cos();
    let p2 = (p * c + h * s).normalized();
    let h2 = h * c - p * s;
    let h2 = (h2 - p2 * p2.dot(h2)).normalized();
    (p2, h2)
}

/// Turns heading `h` at `p` by `angle` radians.
pub(super) fn turn(p: Vec3, h: Vec3, angle: f64) -> Vec3 {
    let (s, c) = angle.sin_cos();
    let h2 = h * c + p.cross(h) * s;
    (h2 - p * p.dot(h2)).normalized()
}

fn ground(ctx: &AnimalContext, seed: u64) -> [Relief; 3] {
    [
        Relief::new(ctx.grid, seed),
        Relief::thickets(ctx.grid, seed),
        Relief::stands(ctx.grid, seed),
    ]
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
            ground: None,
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

    /// When the next of them is due, quanta of sim time.
    pub fn next_due(&self) -> Option<u64> {
        self.animals.iter().map(|a| a.next).min()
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
            s.dormant += a.dormant as usize;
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
        let [relief, ..] = self.ground.get_or_insert_with(|| ground(ctx, self.seed));
        let lean = (genome.maturity as f64 * genome.adult_lean()).max(genome.offspring_lean());
        let body = Brood {
            count: 1,
            lean,
            glycogen: super::body::GLYCOGEN_PER_KG * lean,
            fat: 0.5 * genome.fat_capacity(lean),
        };
        let level = ctx.coarsest;
        let q = level.quanta();
        let warm = genome.endothermy >= 0.5;
        let speed = |m| Physiology::new(&genome, lean, 0.0, m, 1.0).top_speed;
        let swims = speed(Medium::Water) > speed(Medium::Land);
        let id = self
            .registry
            .insert(genome.clone(), None, ctx.planet_seconds);
        let mut rng = Rng::stream(self.seed, INTRODUCE_DOMAIN, self.next_serial, ctx.now);
        for i in 0..count {
            let cell = cells[i % cells.len()];
            let centre = ctx.grid.position(cell);
            let (e, n) = ctx.grid.east_north(cell);
            let radius = (ctx.grid.area(cell) / std::f64::consts::PI).sqrt();
            let mut spot = || {
                let r = 0.5 * radius * rng.f64().sqrt();
                let a = rng.f64() * std::f64::consts::TAU;
                let p = (centre + (e * a.cos() + n * a.sin()) * r.tan()).normalized();
                let here = ctx.grid.locate_from(cell, p);
                (p, here, relief.rank(here, p))
            };
            let (mut p, mut here, mut rank) = spot();
            // Whoever sets them down does so where they can live: on dry land,
            // or in water.
            for _ in 0..SPOTS {
                let place = stand(ctx.terrain, ctx.climate, &Site::plain(1.0), here, rank);
                if place.is_water() == swims {
                    break;
                }
                (p, here, rank) = spot();
            }
            let heading = random_heading(p, &mut rng);
            let fate = -(1.0 - rng.f64()).ln();
            self.next_serial += 1;
            let mut animal = Animal::born(
                &genome,
                self.next_serial,
                id,
                0,
                p,
                heading,
                here,
                rank,
                body,
                fate,
                warmth(warm, surroundings(ctx.climate, ctx.terrain, here)),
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
        let mixed = life.params.mixed_layer;
        let ground = self.ground.get_or_insert_with(|| ground(ctx, self.seed));
        let w = Stepper::new(ctx, ground, self.seed, self.scale, mixed);
        let mut world = World {
            vegetation,
            life,
            change: &mut change,
            totals: &mut self.totals,
        };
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
            let out = w.step_one(a, g, &mut rng, &mut world);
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
                let lies = w.resting_place(a, &world);
                let (c, n) = (a.carbon() / area, a.nitrogen() / area);
                world.vegetation.add_litter(a.cell, lies, c, n);
                let totals = &mut world.totals;
                match cause {
                    Death::Starved => totals.starved += 1,
                    Death::Aged => totals.aged += 1,
                    Death::Dried => totals.dried += 1,
                    Death::Overheated => totals.overheated += 1,
                    Death::Chilled => totals.chilled += 1,
                    Death::Suffocated => totals.suffocated += 1,
                    Death::Poisoned => totals.poisoned += 1,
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
            let parent_warm = self.registry.genome(parent.lineage).endothermy >= 0.5;
            let genome = self.registry.genome(lineage);
            let warm = genome.endothermy >= 0.5 && !parent_warm;
            self.next_serial += 1;
            let mut young = Animal::born(
                genome,
                self.next_serial,
                lineage,
                parent.generation + 1,
                parent.position,
                nb.heading,
                parent.cell,
                parent.rank,
                nb.brood,
                nb.fate,
                warmth(warm, parent.temperature),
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
        write(self.totals.dried);
        write(self.totals.overheated);
        write(self.totals.chilled);
        write(self.totals.suffocated);
        write(self.totals.poisoned);
        write(self.totals.crossings);
        for a in &self.animals {
            write(a.serial);
            write(a.lineage as u64);
            write(a.cell as u64);
            write(a.level as u64);
            write(a.dormant as u64);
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
                a.rank,
                a.bared,
                a.ford.map_or(0.0, |f| f.left),
                a.ford.map_or(0.0, |f| f.swept),
                a.age,
                a.damage,
                a.breathless,
                a.poison_eaten,
                a.poison,
                a.bank.unwrap_or(-1.0),
                a.hazard,
                a.temperature,
                a.water,
                a.salt,
            ] {
                write(v.to_bits());
            }
            for v in a.gut {
                write(v.to_bits());
            }
            write(a.edge as u64);
            a.mind.hash_words(write);
        }
        write(self.registry.total_ever());
    }
}

/// Marks "no lineage" (nothing was introduced).
pub const EMPTY_LINEAGE: LineageId = dirtbox_core::lineage::EMPTY;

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
