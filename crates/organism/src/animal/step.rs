//! One animal's step (design §7.8, §4.10): it moves over the living surface,
//! eats what grows where it stands, drinks where it comes to water, and lives
//! on that until its next step.

use dirtbox_chemistry::metabolism::{N_PER_C, NIT, O2, P_PER_C, PHOS, oxygen_solubility};
use dirtbox_chemistry::{AtmosphereChange, Biosphere, Habitat, Module, StrainId};
use dirtbox_climate::physics::saturated_column_water;
use dirtbox_core::time::QUANTUM_SECONDS;
use dirtbox_core::{Rng, StepLevel, Vec3};
use dirtbox_grid::CellId;

use super::body::{
    BODY_TEMPERATURE, COMPONENTS, FoodKind, Medium, PROTEIN, PROTEIN_C_PER_N, Physiology,
};
use super::genome::AnimalGenome;
use super::individual::{Animal, Brood, Conditions, DRY_PER_C, Death, Ford};
use super::population::{AnimalContext, AnimalTotals, surroundings, travel, turn};
use super::surface::{Flat, Reach, Relief, Stand, downstream, meets, rivers, stand};
use super::water::{Around, MELTS, OXYGEN_TODAY, SNOW_HEAT, WATER_HEAT};
use crate::growth::P_PER_N;
use crate::places::Place;
use crate::vegetation::Vegetation;

const WEATHER_DOMAIN: u64 = 0xD3EE;
/// A body moves at this share of its top aerobic speed while foraging.
const CRUISE: f64 = 0.3;
/// Random turning, rad per √s at `turning` = 1 (a correlated random walk).
const TURN_RATE: f64 = 0.3;
/// A body that comes to the other medium (land to water or back) is held at the
/// shore unless it moves at least this share as fast there.
const SHORE: f64 = 0.5;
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
/// Rain on a day on which it rains, kg m⁻² s⁻¹ (8 mm a day). The climate gives
/// the mean; the less falls, the fewer days it falls on.
const SHOWER: f64 = 8.0 / 86_400.0;
/// Mean humidity above which nights reach the dew point, and the share of time
/// for which dew lies in the dampest air.
const DEWY: f64 = 0.75;
const DEW_LIES: f64 = 0.4;
/// Water that lies in drops on wet leaves and ground, kg m⁻².
const DROPS: f64 = 0.2;
/// Brooks too small for the map lie this far apart, as a share of a cell's
/// radius: an animal that has moved so far may have come upon another.
const BROOKS_LIE: f64 = 0.2;
/// Fastest that a body of 1 kg laps water up, kg s⁻¹ (a deer takes 3 L/min).
const LAPS: f64 = 2.5e-3;
/// Colder than this, open water and wet ground are frozen, K.
const FROZEN: f64 = 271.5;
/// Ice this thick on a lake keeps animals from its water, m.
const LAKE_ICE: f64 = 0.02;
/// Thickness of ice that bears a body of 1 kg, m; it grows as the square root
/// of the mass (5 cm for a person).
const BEARS: f64 = 0.0056;
/// Snow on the ground that an animal can eat, kg m⁻², and the share of its
/// spare breath with which it warms what it eats (hard shivering takes about as
/// much).
const SNOWY: f64 = 2.0;
const SNOW_MEAL: f64 = 0.25;
/// Most of its water that a body may lose to the air in one step.
const DRIES_BY_STEPS: f64 = 0.02;

// --- Food ---------------------------------------------------------------------
/// Time that a mouth takes to go over all that it reaches from one spot, s.
const PICKS_OVER: f64 = 16.0;
/// Time in which bitten plants grow back, s of their own clock (a month).
const GROWS_BACK: f64 = 30.0 * 86_400.0;
/// Water in litter, kg per kg of dry matter, from dry air, from damp air and
/// from soaked ground.
const LITTER_WATER: [f64; 3] = [0.08, 0.17, 2.0];
/// Water in microbes, kg per kg of dry matter.
const MICROBE_WATER: f64 = 4.0;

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

/// Per-step constants shared by every animal.
pub(super) struct Stepper<'a> {
    ctx: &'a AnimalContext<'a>,
    relief: &'a Relief,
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
        relief: &'a Relief,
        seed: u64,
        scale: f64,
        mixed: f64,
    ) -> Self {
        let s2 = scale * scale;
        Self {
            ctx,
            relief,
            seed,
            gravity: ctx.planet.relative_gravity(),
            radius: ctx.planet.body.radius() * scale,
            scale,
            // Guard: an animal always takes at least what it eats itself.
            plant_impact: (ctx.plant_rate / s2).max(1.0),
            microbe_impact: (ctx.microbe_rate / s2).max(1.0),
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

        let mut speed = g.activity as f64 * CRUISE * top_speed;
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
            // A correlated random walk until brains steer (Phase 5).
            a.heading = turn(
                a.position,
                a.heading,
                rng.normal() * g.turning as f64 * TURN_RATE * dt.sqrt(),
            );
            let walked = self.walk(a, g, &phys, &here, speed * dt, world);
            let shore = walked.shore;
            here = self.here(g, a, world);
            here.drinkable = here.drinkable.or(shore);
            walked.moved
        };
        // What it has bitten off around it grows back, and what it walks to is
        // fresh.
        a.bared *= (-moved / phys.reach - dt * ctx.plant_rate / GROWS_BACK).exp();

        let cell = here.cell;
        if dt > 0.0 && !a.sated(g, &phys) && !a.dormant && a.ford.is_none() {
            self.feed(a, &phys, &here, speed, dt * strength, dt, world);
        }
        let snow_melted = if dt > 0.0 {
            let spare = SNOW_MEAL * breath.max(0.0);
            self.find_water(a, g, &phys, &here, moved, speed, spare, dt, rng, world)
        } else {
            0.0
        };
        let area = self.geo_area(cell);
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
            let bears = LAKE_ICE.max(BEARS * phys.mass.sqrt());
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
                    let swims = Physiology::new(g, a.lean, a.fat, Medium::Water, self.gravity)
                        .top_speed
                        >= SHORE * phys.top_speed;
                    walked.moved = to;
                    walked.shore = Some(ctx.climate.salt.river[m.reach.source as usize] * 1e3);
                    self.put(a, bank, along);
                    if wades || swims {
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
                        a.heading = -a.heading;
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
            if beyond < SHORE * phys.top_speed {
                walked.moved = 0.0;
                walked.shore = self.surrounds(cell, there, medium, world).drinkable;
                (p, h, cell) = (a.position, -a.heading, a.cell);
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
        if ice < LAKE_ICE.max(BEARS * a.mass().sqrt()) {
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

    // --- Drinking -------------------------------------------------------------

    /// Whether leaves and ground are wet today: with rain or meltwater, or with
    /// dew. Every animal in a cell has the same weather.
    fn wet_out(&self, cell: CellId, around: &Around) -> bool {
        let i = cell as usize;
        let day = self.ctx.planet.calendar().day_length;
        let today = (self.ctx.planet_seconds / day) as u64;
        let rain = 1.0 - (-self.ctx.climate.precipitation[i].max(0.0) / SHOWER).exp();
        let dew = DEW_LIES * ((around.humidity - DEWY) / (1.0 - DEWY)).clamp(0.0, 1.0);
        let mut sky = Rng::stream(self.seed, WEATHER_DOMAIN, cell as u64, today);
        sky.chance(1.0 - (1.0 - rain) * (1.0 - dew))
    }

    /// Drinks the water at hand: what it stands or swims in, the river or lake
    /// at whose edge it stopped, drops that lie on everything after rain, and
    /// brooks, as often as its wandering leads to them. Where all is frozen,
    /// warm bodies eat snow, with `spare` W of breath to melt it. Returns the
    /// heat that this takes, J.
    #[allow(clippy::too_many_arguments)]
    fn find_water(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        phys: &Physiology,
        here: &Here,
        moved: f64,
        speed: f64,
        spare: f64,
        dt: f64,
        rng: &mut Rng,
        world: &mut World,
    ) -> f64 {
        if a.thirst(g) <= 0.0 {
            return 0.0;
        }
        let laps = LAPS * a.lean.powf(0.75) * dt;
        let around = &here.around;
        let drunk = &mut world.totals.drunk;
        if let Some(salinity) = here.drinkable {
            *drunk += a.drink(g, phys, salinity, laps, dt);
        }
        if around.medium == Medium::Water {
            return 0.0;
        }
        let i = here.cell as usize;
        let climate = self.ctx.climate;
        if around.temperature < FROZEN {
            if g.endothermy < 0.5 || a.dormant || climate.snow(i) < SNOWY {
                return 0.0;
            }
            // No faster than its breath can feed the fire that melts it.
            let warms = MELTS
                + WATER_HEAT * (a.temperature - 273.15).max(0.0)
                + SNOW_HEAT * (273.15 - around.temperature);
            let kg = a.drink(g, phys, 0.0, laps.min(spare * dt / warms), dt);
            *drunk += kg;
            return kg * warms;
        }
        if self.wet_out(here.cell, around) {
            let drops = DROPS * sweep(phys, speed) * dt;
            *drunk += a.drink(g, phys, 0.0, laps.min(drops), dt);
        }
        let places = moved / (BROOKS_LIE * self.living_cell(here.cell));
        let finds = 1.0 - (1.0 - climate.land.brooks(i)).powf(places);
        if finds > 0.0 && rng.chance(finds) {
            *drunk += a.drink(g, phys, climate.salt.ground[i] * 1e3, laps, dt);
        }
        0.0
    }

    // --- Eating ---------------------------------------------------------------

    /// Food that grows or lies where the animal stands, mol C per m² of this
    /// kind of place, and the share of the cell that such places cover.
    fn on_offer(&self, here: &Here, phys: &Physiology, world: &World) -> [(f64, f64); 3] {
        let (vegetation, life) = (&*world.vegetation, &*world.life);
        let cell = here.cell;
        let sea = here.stand == Stand::Sea;
        let shares = &vegetation.site(cell).shares;
        let per = |amount: f64, share: f64| {
            // Guard: a place too small to be on the map holds nothing.
            if share > 1e-6 {
                (amount / share, share)
            } else {
                (0.0, 0.0)
            }
        };
        let (leaves, litter) = match here.place(vegetation) {
            // Over the shelf and off it.
            Some(_) if sea => (
                (vegetation.reachable_leaves(cell, phys.reach), 1.0),
                (0.0, 0.0),
            ),
            Some(place) => {
                let dead = vegetation.dead(cell);
                let lies = match place {
                    Place::Ground | Place::Shore => {
                        shares[Place::Ground.index()] + shares[Place::Shore.index()]
                    }
                    Place::Marsh => dead.marsh,
                    Place::Shallows => shares[place.index()],
                };
                (
                    per(
                        vegetation.leaves_at(cell, place, phys.reach),
                        shares[place.index()],
                    ),
                    per(dead.lies_in(place), lies),
                )
            }
            None => ((0.0, 0.0), (0.0, 0.0)),
        };
        let habitat = here.habitat();
        let microbes = if here.stand == Stand::Ice {
            (0.0, 0.0)
        } else {
            let all: f64 = within_reach(life, cell, habitat, here.stand.is_water())
                .map(|s| s.1)
                .sum();
            per(all, life.shape(cell).share(habitat))
        };
        [leaves, litter, microbes]
    }

    /// Eats: food found while searching and handled at the mouth's pace
    /// (Holling type II), up to what the gut has room for. `eats` is the time
    /// that it has for it, of a step of `dt` s.
    #[allow(clippy::too_many_arguments)]
    fn feed(
        &self,
        a: &mut Animal,
        phys: &Physiology,
        here: &Here,
        speed: f64,
        eats: f64,
        dt: f64,
        world: &mut World,
    ) {
        let cell = here.cell;
        let area = self.geo_area(cell);
        let afloat = here.stand.is_water();
        let room = (phys.gut_capacity - a.gut.iter().sum::<f64>()).max(0.0);
        if room <= 0.0 {
            return;
        }
        let offered = self.on_offer(here, phys, world);
        // Biting: what grows on the ground it passes, and what is left of what
        // it reaches from where it stands. Crusts on land, but not plankton, can
        // be scraped up.
        let passes = 2.0 * phys.reach * speed;
        let circle = std::f64::consts::PI * phys.reach * phys.reach;
        let picks = circle * (1.0 - a.bared) * -(-dt / PICKS_OVER).exp_m1() / dt;
        let found = [
            offered[0].0,
            offered[1].0,
            if afloat { 0.0 } else { offered[2].0 },
        ]
        .map(|x| (passes + picks) * x);
        let total: f64 = found.iter().sum();
        let bitten = if phys.bite_rate > 0.0 && total > 0.0 {
            total / (1.0 + total / phys.bite_rate)
        } else {
            0.0
        };
        let mut rate = found.map(|x| if total > 0.0 { bitten * x / total } else { 0.0 });
        // Filtering plankton from the mixed water.
        if afloat {
            let depth = match here.stand {
                Stand::Sea => self.mixed,
                _ => self.ctx.climate.lakes.top[cell as usize].max(0.01),
            };
            rate[FoodKind::Microbes.index()] += phys.clearance * offered[2].0 / depth;
        }
        let want: f64 = rate.iter().sum::<f64>() * eats;
        if want <= 0.0 {
            return;
        }
        let fill = (room / want).min(1.0);
        if total > 0.0 {
            let picked = bitten * eats * fill * picks / (passes + picks);
            let there = circle * total / (passes + picks);
            a.bared = (a.bared + picked / there).min(1.0);
        }
        for kind in FoodKind::ALL {
            let k = kind.index();
            let mut intake = rate[k] * eats * fill;
            if intake <= 0.0 {
                continue;
            }
            let impact = match kind {
                FoodKind::Microbes => self.microbe_impact,
                _ => self.plant_impact,
            };
            let most = offered[k].0 * offered[k].1;
            let mut removal = intake * impact / area;
            if removal > most {
                // Guard: the many can't eat more than there is.
                intake *= most / removal;
                removal = most;
            }
            self.swallow(a, phys, here, kind, intake, removal, world);
        }
    }

    /// Swallows `intake` mol C of one kind of food, while the many that the
    /// animal stands for take `removal` mol C per m² of cell.
    #[allow(clippy::too_many_arguments)]
    fn swallow(
        &self,
        a: &mut Animal,
        phys: &Physiology,
        here: &Here,
        kind: FoodKind,
        intake: f64,
        removal: f64,
        world: &mut World,
    ) {
        let cell = here.cell;
        let area = self.geo_area(cell);
        let habitat = here.habitat();
        let place = here.place(world.vegetation).unwrap_or(Place::Ground);
        // Its juice, kg m⁻², is as salty as what it grew in.
        let (c, mut n, juice) = match kind {
            FoodKind::Leaves => world.vegetation.graze(cell, place, phys.reach, removal),
            FoodKind::Litter => {
                let (c, n) = world.vegetation.take_litter(cell, place, removal);
                let wet = match place {
                    Place::Marsh | Place::Shallows => 1.0,
                    _ => self.ctx.climate.land.surface_wetness(cell as usize),
                };
                let [dry, damp, soaked] = LITTER_WATER;
                let holds = dry + damp * here.around.humidity + soaked * wet;
                (c, n, c * DRY_PER_C * holds)
            }
            FoodKind::Microbes => {
                let afloat = here.stand.is_water();
                let (c, n) = take_microbes(world.life, cell, habitat, afloat, removal);
                (c, n, c * DRY_PER_C * MICROBE_WATER)
            }
        };
        if c <= 0.0 {
            return;
        }
        // Protein holds at most 95% of food carbon; any nitrogen beyond that is
        // released to the soil or water as it is chewed.
        let n_cap = 0.95 / PROTEIN_C_PER_N * c;
        if n > n_cap {
            let pool = world.life.pools_at(cell, habitat);
            pool[NIT] += n - n_cap;
            pool[PHOS] += (n - n_cap) * P_PER_N;
            n = n_cap;
        }
        let n_per_c = n / c;
        let taken = c * area;
        let intake = intake.min(taken);
        a.eat(
            kind,
            intake,
            n_per_c,
            intake * juice / c,
            here.around.salinity,
        );
        let k = kind.index();
        world.totals.eaten[k] += intake;
        world.totals.removed[k] += taken;

        // The animals this one stands for digest the rest at once: what they
        // absorb is breathed out, and its nitrogen excreted; the rest is dung.
        let rest = taken - intake;
        let comp = kind.composition(n_per_c);
        let absorbed_c: f64 = (0..COMPONENTS)
            .map(|j| comp[j] * phys.absorption[j])
            .sum::<f64>()
            * rest;
        let absorbed_n = comp[PROTEIN] * phys.absorption[PROTEIN] * rest / PROTEIN_C_PER_N;
        world.change.co2 += absorbed_c;
        let pool = world.life.pools_at(cell, habitat);
        pool[NIT] += absorbed_n / area;
        pool[PHOS] += absorbed_n * P_PER_N / area;
        world.vegetation.add_litter(
            cell,
            here.lies(),
            (rest - absorbed_c) / area,
            (rest * n_per_c - absorbed_n) / area,
        );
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

/// How far a walk went, m, and the salt in the water that ended it, g/kg.
struct Walked {
    moved: f64,
    shore: Option<f64>,
}

/// Ground that an animal sweeps with its mouth, m² s⁻¹: what it passes while
/// searching at `speed` m/s, and what it reaches from where it stands.
fn sweep(phys: &Physiology, speed: f64) -> f64 {
    2.0 * phys.reach * (speed + phys.reach / 10.0)
}

/// The microbes in a habitat of a cell that animals can get at, with their
/// biomass, mol C per m² of cell: all the plankton of open water, but on land
/// and in marshes only what lives on light and so grows on top. The others are
/// inside the soil.
fn within_reach(
    life: &Biosphere,
    cell: CellId,
    habitat: Habitat,
    afloat: bool,
) -> impl Iterator<Item = (StrainId, f64)> + '_ {
    let on_top = move |id: StrainId| {
        life.strain(id).is_some_and(|s| {
            s.genome.has(Module::OxygenicPhotosynthesis)
                || s.genome.has(Module::AnoxygenicPhotosynthesis)
        })
    };
    let strains = life.strains_at(cell, habitat).into_iter();
    strains.filter(move |s| afloat || on_top(s.0))
}

/// Eats `amount` mol C per m² of cell of the microbes within reach, from each
/// strain in proportion. Returns (mol C m⁻², mol N m⁻²) taken into the gut.
/// Microbes carry a little more nitrogen per phosphorus than animal tissue; the
/// difference goes to the water or soil as it is eaten, so that both stay
/// exact.
fn take_microbes(
    life: &mut Biosphere,
    cell: CellId,
    habitat: Habitat,
    afloat: bool,
    amount: f64,
) -> (f64, f64) {
    let strains: Vec<_> = within_reach(life, cell, habitat, afloat).collect();
    let total: f64 = strains.iter().map(|s| s.1).sum();
    if total <= 0.0 || amount <= 0.0 {
        return (0.0, 0.0);
    }
    let share = (amount / total).min(1.0);
    let mut c = 0.0;
    for (id, b) in strains {
        c += life.take_biomass(cell, habitat, id, b * share);
    }
    let n = c * P_PER_C / P_PER_N;
    life.pools_at(cell, habitat)[NIT] += c * N_PER_C - n;
    (c, n)
}
