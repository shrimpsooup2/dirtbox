//! Drinking and eating. A mouth comes upon what grows and lies around it in
//! proportion to how much there is, and takes or leaves each kind by its taste.

use dirtbox_chemistry::metabolism::{N_PER_C, NIT, P_PER_C, PHOS};
use dirtbox_chemistry::{Biosphere, Habitat, Module, StrainId};
use dirtbox_core::{Rng, Vec3};
use dirtbox_grid::CellId;

use super::{FROZEN, Here, Stepper, World};
use crate::animal::body::{
    COMPONENTS, FoodKind, LIGNIN, Medium, PROTEIN, PROTEIN_C_PER_N, Physiology,
};
use crate::animal::brain::{Act, TASTES};
use crate::animal::genome::AnimalGenome;
use crate::animal::individual::{Animal, DRY_PER_C};
use crate::animal::surface::{Stand, clump, mosaic};
use crate::animal::water::{Around, MELTS, SNOW_HEAT, WATER_HEAT};
use crate::growth::{LEAF_CN, P_PER_N, RESORPTION, SLA};
use crate::places::Place;
use crate::water::held;

const WEATHER_DOMAIN: u64 = 0xD3EE;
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
/// Snow on the ground that an animal can eat, kg m⁻².
const SNOWY: f64 = 2.0;

/// Time that a mouth takes to go over all that it reaches from one spot, s.
const PICKS_OVER: f64 = 16.0;
/// Water in litter, kg per kg of dry matter, from dry air, from damp air and
/// from soaked ground.
const LITTER_WATER: [f64; 3] = [0.08, 0.17, 2.0];
/// A mouth can't shave closer to the ground than this share of its owner's reach:
/// a snail rasps a film of algae off a stone, of which a deer's lips feel
/// nothing. And the thickness of such a film, m per mol C m⁻².
const SHAVES: f64 = 1e-3;
const FILM: f64 = 1.2e-4;
/// Water in microbes, kg per kg of dry matter.
const MICROBE_WATER: f64 = 4.0;
/// What tastes half as strong as can be: water in food, kg per kg of dry matter,
/// and the shares of its carbon in lignin and in protein.
const JUICY: f64 = 4.0;
const TOUGH: f64 = 0.1;
const RICH: f64 = 0.1;

/// Nitrogen in withered leaves, mol per mol of carbon.
const WITHERED_N: f64 = (1.0 - RESORPTION) / LEAF_CN;

/// One kind of food where an animal stands.
#[derive(Clone, Copy, Debug)]
pub(super) struct Food {
    pub kind: FoodKind,
    /// The plants whose leaves they are, green or withered (see
    /// [`crate::vegetation::Forage`]).
    cohort: Option<usize>,
    /// How much there is at this spot, and in the whole cell, mol C m⁻².
    pub at_hand: f64,
    in_all: f64,
    taste: [f32; TASTES],
    /// Poison, relative to the most poisonous leaves.
    poison: f64,
}

/// What an animal's mouth did in a step.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Meal {
    /// How busy it was, 0–1, and the mean taste of what went in.
    pub busy: f64,
    pub taste: [f32; TASTES],
}

fn taste(kind: FoodKind, n_per_c: f64, juice: f64, scent: [f32; 2]) -> [f32; TASTES] {
    let made_of = kind.composition(n_per_c);
    let tastes = |of: f64, half: f64| (of / (of + half)) as f32;
    [
        tastes(juice, JUICY),
        tastes(made_of[LIGNIN], TOUGH),
        tastes(made_of[PROTEIN], RICH),
        scent[0],
        scent[1],
    ]
}

impl Stepper<'_> {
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
    pub(super) fn find_water(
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
        let effort = match g.brain.is_empty() {
            true => 1.0,
            false => a.mind.wants(Act::Drink).max(0.0),
        };
        let laps = effort * LAPS * a.lean.powf(0.75) * dt;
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

    /// The food that grows or lies at `p`, where the animal is.
    pub(super) fn on_offer(
        &self,
        here: &Here,
        phys: &Physiology,
        p: Vec3,
        world: &World,
    ) -> Vec<Food> {
        let (vegetation, life) = (&*world.vegetation, &*world.life);
        let cell = here.cell;
        let sea = here.stand == Stand::Sea;
        let shares = &vegetation.site(cell).shares;
        let mut foods = Vec::new();
        // Guard: a place too small to be on the map holds nothing.
        let mut add = |food: Food, share: f64| {
            if share > 1e-6 && food.in_all > 0.0 && food.at_hand > 0.0 {
                let at_hand = food.at_hand / share;
                foods.push(Food { at_hand, ..food });
            }
        };
        if let Some(place) = here.place(vegetation) {
            // Over the shelf and off it, plants of the sea are spread evenly.
            let share = if sea { 1.0 } else { shares[place.index()] };
            let thick = if sea {
                1.0
            } else {
                let [all, _] = vegetation.leaf_area_at(cell, place, phys.reach);
                clump(all, || self.thickets.rank(cell, p))
            };
            let litter_holds = self.litter_holds(here, place);
            // Each kind has stands of its own, in an order that lasts.
            let mut plants: Vec<_> = vegetation.forage(cell, place, phys.reach).collect();
            plants.sort_by_key(|f| (f.lineage, f.cohort));
            let all: f64 = plants.iter().map(|f| f.all).sum();
            let there = if plants.len() > 1 && all > 0.0 {
                let shares: Vec<f64> = plants.iter().map(|f| f.all / all).collect();
                mosaic(&shares, self.mosaic.rank(cell, p))
            } else {
                vec![1.0; plants.len()]
            };
            for (f, stands) in plants.iter().zip(there) {
                let g = vegetation.registry().genome(f.lineage);
                let juice = held(g) * SLA / DRY_PER_C;
                let food = Food {
                    kind: FoodKind::Leaves,
                    cohort: Some(f.cohort),
                    at_hand: f.leaves * thick * stands,
                    in_all: f.leaves,
                    taste: taste(FoodKind::Leaves, 1.0 / LEAF_CN, juice, g.scent),
                    poison: g.toxin as f64,
                };
                add(food, share);
                // As leaves wither they become litter: they dry out, their plant
                // draws what is worth keeping back, and poisons and scents break
                // down.
                let food = Food {
                    kind: FoodKind::Litter,
                    at_hand: f.withered * thick * stands,
                    in_all: f.withered,
                    taste: taste(FoodKind::Litter, WITHERED_N, litter_holds, [0.0; 2]),
                    poison: 0.0,
                    ..food
                };
                add(food, share);
            }
            if !sea {
                let dead = vegetation.dead(cell);
                let lies = match place {
                    Place::Ground | Place::Shore => {
                        shares[Place::Ground.index()] + shares[Place::Shore.index()]
                    }
                    Place::Marsh => dead.marsh,
                    Place::Shallows => shares[place.index()],
                };
                let litter = dead.lies_on(place);
                let food = Food {
                    kind: FoodKind::Litter,
                    cohort: None,
                    at_hand: litter * thick,
                    in_all: litter,
                    taste: taste(FoodKind::Litter, 0.01, litter_holds, [0.0; 2]),
                    poison: 0.0,
                };
                add(food, lies);
            }
        }
        if here.stand != Stand::Ice {
            let habitat = here.habitat();
            let all: f64 = within_reach(life, cell, habitat, here.stand.is_water())
                .map(|s| s.1)
                .sum();
            let share = life.shape(cell).share(habitat);
            let left = match here.stand.is_water() {
                true => 0.0,
                false => SHAVES * phys.reach / FILM * share,
            };
            let food = Food {
                kind: FoodKind::Microbes,
                cohort: None,
                at_hand: (all - left).max(0.0),
                in_all: all,
                taste: taste(FoodKind::Microbes, N_PER_C, MICROBE_WATER, [0.0; 2]),
                poison: 0.0,
            };
            add(food, share);
        }
        foods
    }

    /// Water in the litter of a place, kg per kg of dry matter.
    fn litter_holds(&self, here: &Here, place: Place) -> f64 {
        let wet = match place {
            Place::Marsh | Place::Shallows => 1.0,
            _ => self.ctx.climate.land.surface_wetness(here.cell as usize),
        };
        let [dry, damp, soaked] = LITTER_WATER;
        dry + damp * here.around.humidity + soaked * wet
    }

    /// Eats: food found while searching and handled at the mouth's pace
    /// (Holling type II), of the kinds that the brain accepts, up to what the
    /// gut has room for. `eats` is the time that it has for it, of a step of
    /// `dt` s.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn feed(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        phys: &Physiology,
        here: &Here,
        speed: f64,
        eats: f64,
        dt: f64,
        world: &mut World,
    ) -> Meal {
        let mut meal = Meal::default();
        let area = self.geo_area(here.cell);
        let afloat = here.stand.is_water();
        let room = (phys.gut_capacity - a.gut.iter().sum::<f64>()).max(0.0);
        if room <= 0.0 || eats <= 0.0 {
            return meal;
        }
        let foods = self.on_offer(here, phys, a.position, world);
        let takes: Vec<f64> = foods
            .iter()
            .map(|f| match g.brain.is_empty() {
                true => 1.0,
                false => a.mind.accepts(&g.brain, &f.taste),
            })
            .collect();
        // Biting: what grows on the ground it passes, and what is left of what
        // it reaches from where it stands. Crusts on land, but not plankton, can
        // be scraped up.
        let passes = 2.0 * phys.reach * speed;
        let circle = std::f64::consts::PI * phys.reach * phys.reach;
        let picks = circle * (1.0 - a.bared) * -(-dt / PICKS_OVER).exp_m1() / dt;
        let found: Vec<f64> = foods
            .iter()
            .zip(&takes)
            .map(|(f, takes)| match f.kind {
                FoodKind::Microbes if afloat => 0.0,
                _ => (passes + picks) * f.at_hand * takes,
            })
            .collect();
        let total: f64 = found.iter().sum();
        let bitten = if phys.bite_rate > 0.0 && total > 0.0 {
            total / (1.0 + total / phys.bite_rate)
        } else {
            0.0
        };
        // Filtering plankton from the mixed water.
        let depth = match here.stand {
            Stand::Sea => self.mixed,
            _ => self.ctx.climate.lakes.top[here.cell as usize].max(0.01),
        };
        let rate: Vec<f64> = (0..foods.len())
            .map(|k| match foods[k].kind {
                FoodKind::Microbes if afloat => {
                    phys.clearance * foods[k].at_hand * takes[k] / depth
                }
                _ if total > 0.0 => bitten * found[k] / total,
                _ => 0.0,
            })
            .collect();
        let want: f64 = rate.iter().sum::<f64>() * eats;
        if want <= 0.0 {
            return meal;
        }
        let fill = (room / want).min(1.0);
        if total > 0.0 {
            let picked = bitten * eats * fill * picks / (passes + picks);
            let there = circle * total / (passes + picks);
            a.bared = (a.bared + picked / there).min(1.0);
        }
        let mut swallowed = 0.0;
        for (food, rate) in foods.iter().zip(&rate) {
            let mut intake = rate * eats * fill;
            if intake <= 0.0 {
                continue;
            }
            let impact = match food.kind {
                FoodKind::Microbes => self.microbe_impact,
                _ => self.plant_impact,
            };
            let mut removal = intake * impact / area;
            if removal > food.in_all {
                // Guard: the many can't eat more than there is.
                intake *= food.in_all / removal;
                removal = food.in_all;
            }
            let took = self.swallow(a, phys, here, food, intake, removal, world);
            swallowed += took;
            for (mean, taste) in meal.taste.iter_mut().zip(food.taste) {
                *mean += took as f32 * taste;
            }
        }
        if swallowed > 0.0 {
            meal.busy = (swallowed / want.max(phys.bite_rate * eats)).min(1.0);
            meal.taste = meal.taste.map(|t| t / swallowed as f32);
        }
        meal
    }

    /// Swallows `intake` mol C of a food, while the many that the animal stands
    /// for take `removal` mol C per m² of cell. Returns what it got, mol C.
    #[allow(clippy::too_many_arguments)]
    fn swallow(
        &self,
        a: &mut Animal,
        phys: &Physiology,
        here: &Here,
        food: &Food,
        intake: f64,
        removal: f64,
        world: &mut World,
    ) -> f64 {
        let cell = here.cell;
        let area = self.geo_area(cell);
        let habitat = here.habitat();
        let place = here.place(world.vegetation).unwrap_or(Place::Ground);
        // Its juice, kg m⁻², is as salty as what it grew in.
        let (c, mut n, juice) = match (food.kind, food.cohort) {
            (FoodKind::Leaves, Some(cohort)) => world
                .vegetation
                .graze(cell, cohort, phys.reach, false, removal),
            (FoodKind::Leaves | FoodKind::Litter, cohort) => {
                let holds = self.litter_holds(here, place);
                let (c, n) = match cohort {
                    Some(cohort) => {
                        let (c, n, _) = world
                            .vegetation
                            .graze(cell, cohort, phys.reach, true, removal);
                        // What the plant drew back goes to the soil, as when it
                        // sheds them.
                        let kept = n * RESORPTION;
                        let pool = world.life.pools_at(cell, habitat);
                        pool[NIT] += kept;
                        pool[PHOS] += kept * P_PER_N;
                        (c, n - kept)
                    }
                    None => world.vegetation.take_litter(cell, place, removal),
                };
                (c, n, c * DRY_PER_C * holds)
            }
            (FoodKind::Microbes, _) => {
                let afloat = here.stand.is_water();
                let (c, n) = take_microbes(world.life, cell, habitat, afloat, removal);
                (c, n, c * DRY_PER_C * MICROBE_WATER)
            }
        };
        if c <= 0.0 {
            return 0.0;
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
            food.kind,
            intake,
            n_per_c,
            intake * juice / c,
            here.around.salinity,
        );
        a.poison_eaten += intake * food.poison;
        world.totals.poison += intake * food.poison;
        let k = food.kind.index();
        world.totals.eaten[k] += intake;
        world.totals.removed[k] += taken;

        // The animals this one stands for digest the rest at once: what they
        // absorb is breathed out, and its nitrogen excreted; the rest is dung.
        let rest = taken - intake;
        let comp = food.kind.composition(n_per_c);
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
        intake
    }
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
