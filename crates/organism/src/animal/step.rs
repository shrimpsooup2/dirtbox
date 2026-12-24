//! One animal's step (design §7.8, §4.10): it moves over the living surface,
//! eats what grows where it stands, drinks where it comes to water, and lives
//! on that until its next step.

mod feeding;
mod senses;

use dirtbox_chemistry::metabolism::{NIT, O2, PHOS, oxygen_solubility};
use dirtbox_chemistry::{AtmosphereChange, Biosphere, Habitat};
use dirtbox_climate::physics::saturated_column_water;
use dirtbox_core::time::QUANTUM_SECONDS;
use dirtbox_core::{Rng, StepLevel, Vec3};
use dirtbox_grid::CellId;

use super::body::{BODY_TEMPERATURE, Medium, Physiology};
use super::brain::Act;
use super::genome::AnimalGenome;
use super::individual::{Animal, Brood, Conditions, Death, Ford};
use super::population::{AnimalContext, AnimalTotals, surroundings, travel, turn};
use super::surface::{Flat, Reach, Relief, Stand, downstream, meets, rivers, stand};
use super::water::{Around, OXYGEN_TODAY};
use crate::growth::P_PER_N;
use crate::places::Place;
use crate::vegetation::Vegetation;

/// A body without a brain moves at this share of its top aerobic speed while
/// foraging.
const CRUISE: f64 = 0.3;
/// Random turning, rad per √s at `turning` = 1 (a correlated random walk).
const TURN_RATE: f64 = 0.3;
/// Without a brain to decide it, a body that comes to the other medium (land to
/// water or back) is held at the shore unless it moves at least this share as
/// fast there.
const SHORE: f64 = 0.5;
/// A brain steers its body through a right angle at most between two looks
/// around, and this fast, s.
const TURNS: f64 = std::f64::consts::FRAC_PI_2;
const TURNS_IN: f64 = 2.0;
/// Food that comes to so many times the upkeep at rest is as good as it gets.
const FEAST: f64 = 3.0;
/// Most of a cell's radius that an animal moves in one step: it has to notice
/// the hollows that lie in its way.
const NOTICES: f64 = 0.1;

// --- Water --------------------------------------------------------------------
/// A body walks through water no deeper than this share of its reach, and steps
/// or jumps over rivers no wider than this many times it.
const WADES: f64 = 0.5;
const LEAPS: f64 = 4.0;
/// How far from the middle of a river's line on the map its banks are, relative
/// to the reach of who stands there.
const BANK: f64 = 0.1;
/// Speed of crawling on the bed of a lake, relative to that on land.
const ON_THE_BED: f64 = 0.4;
/// Speed at which a river's eddies carry what drifts in it towards a bank,
/// relative to its current.
const EDDIES: f64 = 0.05;
/// Colder than this, open water and wet ground are frozen, K.
const FROZEN: f64 = 271.5;
/// Ice this thick on a lake keeps animals from its water, m.
const LAKE_ICE: f64 = 0.02;
/// Thickness of ice that bears a body of 1 kg, m; it grows as the square root
/// of the mass (5 cm for a person).
const BEARS: f64 = 0.0056;
/// Share of its spare breath with which a body warms the snow that it eats (hard
/// shivering takes about as much).
const SNOW_MEAL: f64 = 0.25;
/// Most of its water that a body may lose to the air in one step.
const DRIES_BY_STEPS: f64 = 0.02;

// --- Food ---------------------------------------------------------------------
/// Time in which bitten plants grow back, s of their own clock (a month).
const GROWS_BACK: f64 = 30.0 * 86_400.0;
/// What one animal's step did that the population must handle.
pub(super) struct Outcome {
    pub birth: Option<Brood>,
    pub death: Option<Death>,
}

/// The living things and the air that animals change.
pub(super) struct World<'a> {
    pub vegetation: &'a mut Vegetation,
    pub life: &'a mut Biosphere,
    pub change: &'a mut AtmosphereChange,
    pub totals: &'a mut AnimalTotals,
}

/// Where an animal is.
#[derive(Clone, Copy, Debug)]
pub(super) struct Here {
    pub cell: CellId,
    pub stand: Stand,
    pub around: Around,
    /// Water that it can drink here, and the salt in it, g/kg.
    pub drinkable: Option<f64>,
}

impl Here {
    /// The plants that grow here, and the microbes.
    fn place(&self, vegetation: &Vegetation) -> Option<Place> {
        match self.stand {
            Stand::Sea => Some(Place::Ground),
            Stand::Land(place) => Some(place),
            Stand::Lake { depth } => {
                (depth <= vegetation.site(self.cell).depth).then_some(Place::Shallows)
            }
            Stand::Ice => None,
        }
    }

    fn habitat(&self) -> Habitat {
        match self.stand {
            Stand::Lake { .. } => Habitat::Lake,
            Stand::Land(Place::Marsh) => Habitat::Marsh,
            _ => Habitat::Ground,
        }
    }

    /// Where dung and bodies come to lie.
    pub fn lies(&self) -> Place {
        match self.stand {
            Stand::Land(place) => place,
            Stand::Lake { .. } => Place::Shallows,
            _ => Place::Ground,
        }
    }
}

use feeding::Meal;

/// Per-step constants shared by every animal.
pub(super) struct Stepper<'a> {
    ctx: &'a AnimalContext<'a>,
    relief: &'a Relief,
    /// Where plants stand thickest, and which kind prevails where.
    thickets: &'a Relief,
    mosaic: &'a Relief,
    /// Where the suns are, and their light at the top of the air, W m⁻².
    suns: Vec<(Vec3, f64)>,
    seed: u64,
    gravity: f64,
    /// Living radius, m.
    radius: f64,
    scale: f64,
    /// How many times its own intake each animal's eating removes from the
    /// world: the real animals it stands for (1/s²) times how much faster
    /// their food lives than the sim clock.
    plant_impact: f64,
    microbe_impact: f64,
    /// Depth plankton is mixed through at sea, m.
    mixed: f64,
}

impl<'a> Stepper<'a> {
    pub fn new(
        ctx: &'a AnimalContext<'a>,
        [relief, thickets, mosaic]: &'a [Relief; 3],
        seed: u64,
        scale: f64,
        mixed: f64,
    ) -> Self {
        let many = |rate: f64| match ctx.alone {
            true => 1.0,
            // Guard: an animal always takes at least what it eats itself.
            false => (rate / (scale * scale)).max(1.0),
        };
        Self {
            ctx,
            relief,
            thickets,
            mosaic,
            suns: ctx
                .planet
                .suns(ctx.planet_seconds)
                .iter()
                .map(|s| (s.direction, s.flux))
                .collect(),
            seed,
            gravity: ctx.planet.relative_gravity(),
            radius: ctx.planet.body.radius() * scale,
            scale,
            // Guard: an animal always takes at least what it eats itself.
            plant_impact: many(ctx.plant_rate),
            microbe_impact: many(ctx.microbe_rate),
            mixed,
        }
    }

    pub fn geo_area(&self, cell: CellId) -> f64 {
        self.ctx.climate.geometry().area[cell as usize]
    }

    /// Radius of a cell on the living surface, m.
    fn living_cell(&self, cell: CellId) -> f64 {
        (self.geo_area(cell) / std::f64::consts::PI).sqrt() * self.scale
    }

    pub fn step_one(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        rng: &mut Rng,
        world: &mut World,
    ) -> Outcome {
        let ctx = self.ctx;
        let dt = (ctx.now - a.last) as f64 * QUANTUM_SECONDS;
        a.last = ctx.now;
        let mut here = self.here(g, a, world);
        let phys = self.physiology(g, a, here.around.medium);
        let pace = if g.endothermy >= 0.5 {
            Physiology::thermal_factor(g, a.temperature.min(BODY_TEMPERATURE))
        } else {
            Physiology::thermal_factor(g, a.temperature)
        };
        // Muscle can't outrun the breath, thirst weakens, and a body that has
        // shut down stays put.
        let breath = phys.water.breathes(&here.around, a.posture()) - phys.resting * pace;
        let strength = if a.dormant { 0.0 } else { a.vigour(g) };
        let top_speed = phys.top_speed.min(phys.speed_on(breath)) * pace * strength;

        let thinks = !g.brain.is_empty() && !a.dormant;
        if thinks {
            self.sense(a, g, &phys, &here, world);
            a.mind.think(&g.brain, phys.nerves, dt, rng);
        }
        let mut speed = match thinks {
            true => a.mind.thrust() * top_speed,
            false => g.activity as f64 * CRUISE * top_speed,
        };
        let moved = if let Some(ford) = &mut a.ford {
            // It swims for the other bank as well as it can.
            speed = top_speed;
            let gains = speed.max(EDDIES * ford.current);
            let time = dt.min(ford.left / gains.max(1e-12));
            ford.left -= gains * time;
            ford.swept += ford.current * time;
            if ford.left <= 1e-6 {
                self.land(a, &phys, world);
                world.totals.crossings += 1;
                here = self.here(g, a, world);
            }
            speed * time
        } else {
            // Without a brain it wanders at random.
            let angle = match thinks {
                true => a.mind.wants(Act::Turn) * TURNS * (-dt / TURNS_IN).exp_m1(),
                false => rng.normal() * g.turning as f64 * TURN_RATE * dt.sqrt(),
            };
            a.heading = turn(a.position, a.heading, angle);
            let walked = self.walk(a, g, &phys, &here, speed * dt, world);
            if walked.held {
                (a.edge, a.bank) = (true, walked.shore);
            } else if walked.moved > BANK * phys.reach {
                (a.edge, a.bank) = (false, None);
            }
            here = self.here(g, a, world);
            here.drinkable = here.drinkable.or(walked.shore).or(a.bank);
            walked.moved
        };
        // What it has bitten off around it grows back, and what it walks to is
        // fresh.
        a.bared *= (-moved / phys.reach - dt * ctx.plant_rate / GROWS_BACK).exp();

        let cell = here.cell;
        // Without a brain, only a full body stops it from eating.
        let hungry = thinks || !a.sated(g, &phys);
        let meal = if dt > 0.0 && hungry && !a.dormant && a.ford.is_none() {
            self.feed(a, g, &phys, &here, speed, dt * strength, dt, world)
        } else {
            Meal::default()
        };
        a.mind.taste = meal.taste;
        let snow_melted = if dt > 0.0 {
            let spare = SNOW_MEAL * breath.max(0.0);
            self.find_water(a, g, &phys, &here, moved, speed, spare, dt, rng, world)
        } else {
            0.0
        };
        let area = self.geo_area(cell);
        let (absorbed, rested, sick) = (a.ledger.absorbed, a.ledger.resting, a.sickness());
        let f = a.metabolise(
            g,
            &phys,
            &Conditions {
                dt,
                around: here.around,
                moved,
                snow_melted,
            },
        );
        if thinks {
            let rested = (a.ledger.resting - rested).max(1e-12);
            let fed = (a.ledger.absorbed - absorbed) / rested / FEAST;
            let sicker = a.sickness() - sick;
            a.mind.learn(&g.brain, meal.busy, fed.min(1.0), sicker, dt);
        }
        world.change.co2 += f.co2;
        let (c, n) = (f.faeces_c / area, f.faeces_n / area);
        world.vegetation.add_litter(cell, here.lies(), c, n);
        let pool = world.life.pools_at(cell, here.habitat());
        pool[NIT] += f.excreted_n / area;
        pool[PHOS] += f.excreted_n * P_PER_N / area;

        // Next step: fine enough to notice leaving the cell and what lies in
        // its way (where food and footing change), coarse otherwise.
        let living_cell = self.living_cell(cell);
        let off = a
            .position
            .dot(ctx.grid.position(cell))
            .clamp(-1.0, 1.0)
            .acos()
            * self.radius;
        let margin = (living_cell - off).max(0.1 * living_cell);
        let way = match &a.ford {
            Some(ford) => ford.left,
            None => (0.5 * margin).min(NOTICES * living_cell),
        };
        let dries = f.evaporated / dt.max(1e-9) / a.water.max(1e-300);
        let dt_max = (way / speed.max(1e-12))
            .min(phys.transit / 10.0)
            .min(DRIES_BY_STEPS / dries.max(1e-300));
        let level = StepLevel::for_max_seconds(dt_max, ctx.finest, ctx.coarsest);
        let q = level.quanta();
        a.level = level.level();
        a.next = (ctx.now / q + 1) * q;
        Outcome {
            birth: f.birth,
            death: f.death,
        }
    }

    /// The body at work in `medium`. What can't swim crawls on the bed.
    fn physiology(&self, g: &AnimalGenome, a: &Animal, medium: Medium) -> Physiology {
        let mut phys = Physiology::new(g, a.lean, a.fat, medium, self.gravity);
        if medium == Medium::Water && phys.top_speed <= 0.0 {
            let land = Physiology::new(g, a.lean, a.fat, Medium::Land, self.gravity);
            phys.top_speed = ON_THE_BED * land.top_speed;
            phys.transport_cost = land.transport_cost;
            phys.drag = 0.0;
        }
        phys
    }

    /// Whether a body can walk through water of `depth` m, and would rather do
    /// so than swim.
    fn wades(&self, g: &AnimalGenome, a: &Animal, depth: f64) -> bool {
        let on = |medium| Physiology::new(g, a.lean, a.fat, medium, self.gravity);
        let land = on(Medium::Land);
        depth < WADES * land.reach && land.top_speed > on(Medium::Water).top_speed
    }

    // --- Moving -------------------------------------------------------------

    /// Walks or swims up to `way` m ahead, as far as it can: to the bank of a
    /// river, into which it goes if it can cross, or to the shore.
    fn walk(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        phys: &Physiology,
        here: &Here,
        way: f64,
        world: &World,
    ) -> Walked {
        let mut walked = Walked {
            moved: way,
            shore: None,
            held: false,
        };
        if way <= 0.0 {
            return walked;
        }
        let ctx = self.ctx;
        let (mut p, mut h) = travel(a.position, a.heading, way / self.radius);
        let mut cell = ctx.grid.locate_from(a.cell, p);

        // Rivers are lines on the map, as wide as they really are.
        if !here.stand.is_water() {
            let least = LEAPS * phys.reach;
            let bears = self.bears(phys.mass);
            let open = |r: &Reach| ctx.climate.lakes.river_ice[r.source as usize] < bears;
            let cells = [a.cell, cell];
            let met = cells[..if cell == a.cell { 1 } else { 2 }]
                .iter()
                .filter_map(|&c| {
                    let flat = Flat::around(ctx.grid, c, self.radius);
                    let lines =
                        rivers(ctx.grid, ctx.terrain, ctx.climate, &flat, c, least).filter(open);
                    meets(lines, flat.of(a.position), flat.of(p))
                })
                .min_by(|x, y| x.at.total_cmp(&y.at));
            if let Some(m) = met {
                // It stops a little short of the line, and lands as far past it.
                let short = (BANK * phys.reach).min(0.5 * m.at * way);
                let to = m.at * way - short;
                let (bank, along) = travel(a.position, a.heading, to / self.radius);
                let there = ctx.grid.locate_from(a.cell, bank);
                if !self.stand_at(world, there, bank).is_water() {
                    let river = m.reach.river;
                    let wades = self.wades(g, a, river.depth);
                    let water = Physiology::new(g, a.lean, a.fat, Medium::Water, self.gravity);
                    let goes = self.plunges(a, g, water.top_speed, phys.top_speed);
                    walked.moved = to;
                    walked.shore = Some(ctx.climate.salt.river[m.reach.source as usize] * 1e3);
                    self.put(a, bank, along);
                    if wades || goes {
                        a.ford = Some(Ford {
                            left: river.width,
                            current: river.speed,
                            swept: 0.0,
                            wades,
                            source: m.reach.source,
                            above: m.reach.outward,
                            leftward: m.leftward,
                        });
                    } else {
                        walked.held = true;
                        if g.brain.is_empty() {
                            a.heading = -a.heading;
                        }
                    }
                    return walked;
                }
            }
        }

        // The shore of a lake or the sea holds back what is out of its element
        // on the other side.
        let there = self.afoot(g, a, cell, self.stand_at(world, cell, p));
        let medium = self.medium(g, a, there);
        if medium != here.around.medium {
            let beyond = self.physiology(g, a, medium).top_speed;
            if !self.plunges(a, g, beyond, phys.top_speed) {
                walked.moved = 0.0;
                walked.held = true;
                walked.shore = self.surrounds(cell, there, medium, world).drinkable;
                let back = if g.brain.is_empty() { -1.0 } else { 1.0 };
                (p, h, cell) = (a.position, a.heading * back, a.cell);
            }
        }
        a.position = p;
        a.heading = h;
        if cell != a.cell || walked.moved > 0.0 {
            a.cell = cell;
            a.rank = self.relief.rank(cell, p);
        }
        walked
    }

    /// Whether an animal goes on into the water, or out of it, where it would
    /// move at `beyond` m/s instead of `speed`.
    fn plunges(&self, a: &Animal, g: &AnimalGenome, beyond: f64, speed: f64) -> bool {
        if g.brain.is_empty() {
            beyond >= SHORE * speed
        } else {
            a.mind.wants(Act::Plunge) > 0.0
        }
    }

    /// Thickness of ice that bears a body of `mass` kg, m.
    fn bears(&self, mass: f64) -> f64 {
        LAKE_ICE.max(BEARS * mass.sqrt())
    }

    /// Climbs out on the far bank, where the current has carried it.
    fn land(&self, a: &mut Animal, phys: &Physiology, world: &World) {
        let Some(ford) = a.ford.take() else {
            return;
        };
        let (p, runs) = downstream(
            self.ctx.grid,
            self.ctx.climate,
            |cell, p| self.stand_at(world, cell, p).is_water(),
            self.radius,
            ford.source,
            ford.above,
            a.position,
            ford.swept,
        );
        let left = p.cross(runs);
        let out = if ford.leftward { left } else { -left };
        let (p, h) = travel(p, out, BANK * phys.reach / self.radius);
        self.put(a, p, h);
    }

    /// Puts an animal at `p`, facing `heading`.
    fn put(&self, a: &mut Animal, p: Vec3, heading: Vec3) {
        a.position = p;
        a.heading = heading;
        a.cell = self.ctx.grid.locate_from(a.cell, p);
        a.rank = self.relief.rank(a.cell, p);
    }

    // --- Surroundings ---------------------------------------------------------

    fn stand_at(&self, world: &World, cell: CellId, p: Vec3) -> Stand {
        self.stands(world, cell, self.relief.rank(cell, p))
    }

    fn stands(&self, world: &World, cell: CellId, rank: f64) -> Stand {
        let site = world.vegetation.site(cell);
        stand(self.ctx.terrain, self.ctx.climate, site, cell, rank)
    }

    /// Thickness of the ice over the water at `stand`, m.
    fn ice(&self, cell: CellId, stand: Stand) -> f64 {
        let climate = self.ctx.climate;
        match stand {
            Stand::Sea => climate.sea_ice[cell as usize],
            Stand::Lake { .. } => climate.lakes.ice[cell as usize],
            _ => 0.0,
        }
    }

    /// Where a body that comes to `stand` ends up: what breathes air walks over
    /// the water if its ice bears it.
    fn afoot(&self, g: &AnimalGenome, a: &Animal, cell: CellId, stand: Stand) -> Stand {
        let ice = self.ice(cell, stand);
        if ice < self.bears(a.mass()) {
            return stand;
        }
        let works = Physiology::new(g, a.lean, a.fat, Medium::Land, self.gravity).water;
        if works.gill_power > works.lung_power {
            stand
        } else {
            Stand::Ice
        }
    }

    /// What it moves in where it stands: long legs reach the bed of shallow
    /// water.
    fn medium(&self, g: &AnimalGenome, a: &Animal, stand: Stand) -> Medium {
        match stand {
            Stand::Lake { depth } if self.wades(g, a, depth) => Medium::Land,
            Stand::Sea | Stand::Lake { .. } => Medium::Water,
            _ => Medium::Land,
        }
    }

    /// Where an animal is, and what surrounds it.
    fn here(&self, g: &AnimalGenome, a: &Animal, world: &World) -> Here {
        let stand = self.stands(world, a.cell, a.rank);
        if let Some(ford) = &a.ford {
            return self.in_river(a.cell, stand, ford);
        }
        let stand = self.afoot(g, a, a.cell, stand);
        let mut here = self.surrounds(a.cell, stand, self.medium(g, a, stand), world);
        if let Stand::Lake { .. } | Stand::Sea = stand
            && here.around.medium == Medium::Water
        {
            // What can't swim lies on the bed, out of reach of the air.
            let water = Physiology::new(g, a.lean, a.fat, Medium::Water, self.gravity);
            here.around.iced |= water.top_speed <= 0.0;
        }
        here
    }

    fn in_river(&self, cell: CellId, stand: Stand, ford: &Ford) -> Here {
        let i = cell as usize;
        let climate = self.ctx.climate;
        let salinity = climate.salt.river[ford.source as usize] * 1e3;
        let water = climate.lakes.river[ford.source as usize];
        let air = climate.temperature[i];
        let mut around = self.air(cell, if ford.wades { air } else { water });
        around.salinity = salinity;
        if !ford.wades {
            around.medium = Medium::Water;
            // Running water is full of air.
            around.water_oxygen = around.air_oxygen;
        }
        Here {
            cell,
            stand,
            around,
            drinkable: Some(salinity),
        }
    }

    fn air(&self, cell: CellId, temperature: f64) -> Around {
        let i = cell as usize;
        let climate = self.ctx.climate;
        let gravity = self.ctx.planet.body.gravity();
        let most = saturated_column_water(climate.temperature[i], gravity);
        Around {
            medium: Medium::Land,
            temperature,
            humidity: (climate.vapour[i] / most.max(1e-9)).clamp(0.0, 1.0),
            air_oxygen: self.ctx.planet.atmosphere.o2,
            water_oxygen: 0.0,
            salinity: 0.0,
            iced: false,
        }
    }

    /// The air or water around a body that stands or swims at `stand`.
    fn surrounds(&self, cell: CellId, stand: Stand, medium: Medium, world: &World) -> Here {
        let i = cell as usize;
        let climate = self.ctx.climate;
        let air = climate.temperature[i];
        let mut around = self.air(cell, air);
        if medium == Medium::Water {
            around.temperature = surroundings(climate, self.ctx.terrain, cell);
        }
        around.medium = medium;
        // How much of today's oxygen `held` mol m⁻³ is worth.
        let worth = |held: f64, celsius: f64, salinity: f64| {
            held.max(0.0) / oxygen_solubility(celsius, salinity) * OXYGEN_TODAY
        };
        let drinkable = match stand {
            Stand::Sea => {
                around.salinity = climate.salt.sea_surface(i) * 1e3;
                around.iced = self.ice(cell, stand) > climate.params.ice_cover_thickness;
                let held = world.life.pool(cell, O2) / self.mixed;
                around.water_oxygen = worth(held, around.temperature - 273.15, around.salinity);
                Some(around.salinity)
            }
            Stand::Lake { .. } => {
                let lakes = &climate.lakes;
                around.salinity = climate.salt.lake_salinity[i] * 1e3;
                around.iced = lakes.ice[i] > LAKE_ICE;
                if medium == Medium::Water {
                    around.temperature = lakes.surface[i];
                }
                let held = world.life.pool_in(cell, Habitat::Lake, O2) / lakes.top[i].max(0.01);
                around.water_oxygen = worth(held, lakes.surface[i] - 273.15, around.salinity);
                (!around.iced).then_some(around.salinity)
            }
            Stand::Land(Place::Marsh) if around.temperature >= FROZEN => {
                Some(climate.salt.ground[i] * 1e3)
            }
            _ => None,
        };
        Here {
            cell,
            stand,
            around,
            drinkable,
        }
    }

    /// Where an animal's body comes to lie.
    pub fn resting_place(&self, a: &Animal, world: &World) -> Place {
        let stand = self.stands(world, a.cell, a.rank);
        Here {
            cell: a.cell,
            stand,
            around: self.air(a.cell, 0.0),
            drinkable: None,
        }
        .lies()
    }
}

/// How far a walk went, m, the salt in the water that ended it, g/kg, and
/// whether it stopped there.
struct Walked {
    moved: f64,
    shore: Option<f64>,
    held: bool,
}
