//! What an animal's organs tell its brain (design §8). Eyes and noses look over
//! a few spots to the left and right of where it is heading; everything else is
//! felt where it stands or inside its body. The brain gets no other news.

use dirtbox_core::Vec3;
use dirtbox_grid::CellId;

use super::{Here, Stepper, World};
use crate::animal::body::{BODY_TEMPERATURE, Medium, Physiology};
use crate::animal::brain::{SENSES, Sense, TASTES};
use crate::animal::genome::AnimalGenome;
use crate::animal::individual::Animal;
use crate::animal::population::{travel, turn};
use crate::animal::surface::{Flat, Stand, clump, nearest, rivers};
use crate::places::Place;

/// Eyes and nose point this far to the left and right of straight ahead,
/// radians (45°).
const ASIDE: f64 = std::f64::consts::FRAC_PI_4;
/// Where along its range the eye rests, near and far.
const GAZE: [f64; 2] = [0.2, 0.7];
/// Where along its range the nose picks up what the air brings.
const WAFTS: f64 = 0.5;
/// Sunlight in which eyes see all that they can, W m⁻² (an overcast day), and
/// how far they see by night, relative to that.
const DAYLIGHT: f64 = 100.0;
const NIGHT: f64 = 0.1;
/// Share of the ground that litter hides, m² per mol C.
const LITTER_LIES: f64 = 0.2;
/// Difference from a mild day that feels hot or cold, K.
const FEELS: f64 = 15.0;
const MILD: f64 = 293.0;

/// What there is at a spot that an animal looks at or smells.
struct Spot {
    /// Share of the ground under food that it could reach, 0–1.
    food: f64,
    /// Whether it is water, or soaked with it.
    water: bool,
    /// Share of the cell that lies lower.
    rank: f64,
}

impl Stepper<'_> {
    /// Sunlight on the ground at `p`, relative to what eyes need, 0–1.
    fn light(&self, p: Vec3) -> f64 {
        let falls: f64 = self
            .suns
            .iter()
            .map(|(toward, flux)| flux * toward.dot(p).max(0.0))
            .sum();
        (falls / DAYLIGHT).min(1.0)
    }

    fn spot(&self, from: CellId, p: Vec3, reach: f64, world: &World) -> Spot {
        let vegetation = &*world.vegetation;
        let cell = self.ctx.grid.locate_from(from, p);
        let rank = self.relief.rank(cell, p);
        let stand = self.stands(world, cell, rank);
        let place = match stand {
            Stand::Land(place) => place,
            Stand::Sea => Place::Ground,
            _ => Place::Shallows,
        };
        let [all, low] = vegetation.leaf_area_at(cell, place, reach);
        let thick = match stand {
            Stand::Sea => 1.0,
            Stand::Ice => 0.0,
            _ => clump(all, || self.thickets.rank(cell, p)),
        };
        Spot {
            food: 1.0 - (-low * thick).exp(),
            water: stand.is_water() || stand == Stand::Land(Place::Marsh),
            rank,
        }
    }

    /// Fills in what the animal's senses report.
    pub(super) fn sense(
        &self,
        a: &mut Animal,
        g: &AnimalGenome,
        phys: &Physiology,
        here: &Here,
        world: &World,
    ) {
        let mut s = [0.0f64; SENSES];
        let light = self.light(a.position);
        let sight = phys.sight * (NIGHT + (1.0 - NIGHT) * light);
        let smell = phys.smell;
        let aside = [
            turn(a.position, a.heading, ASIDE),
            turn(a.position, a.heading, -ASIDE),
        ];
        let look = |side: usize, away: f64| {
            let (p, _) = travel(a.position, aside[side], away / self.radius);
            self.spot(a.cell, p, phys.reach, world)
        };

        // The nearest open river, and which side it is on.
        let river = (sight.max(smell) > 0.0 && !here.stand.is_water())
            .then(|| {
                let ctx = self.ctx;
                let flat = Flat::around(ctx.grid, a.cell, self.radius);
                let bears = self.bears(phys.mass);
                let open = |source: CellId| ctx.climate.lakes.river_ice[source as usize] < bears;
                let lines = rivers(ctx.grid, ctx.terrain, ctx.climate, &flat, a.cell, 0.0)
                    .filter(|r| open(r.source));
                let (away, way, _) = nearest(lines, flat.of(a.position))?;
                let left = flat.along(a.position.cross(a.heading));
                let leftward = (way[0] * left[0] + way[1] * left[1]) / away.max(1e-9);
                Some((away, leftward.clamp(-1.0, 1.0)))
            })
            .flatten();
        let flows = |range: f64, side: usize| {
            river.map_or(0.0, |(away, leftward)| {
                let toward = if side == 0 { leftward } else { -leftward };
                (1.0 - away / range).max(0.0) * (0.5 + 0.5 * toward)
            })
        };

        if phys.sight > 0.0 {
            s[Sense::Light.index()] = light;
            for side in 0..2 {
                let (mut food, mut water) = (0.0, flows(sight, side));
                for gaze in GAZE {
                    let spot = look(side, gaze * sight);
                    food += (1.0 - gaze) * spot.food;
                    if spot.water {
                        water = f64::max(water, 1.0 - gaze);
                    }
                }
                let clear: f64 = GAZE.iter().map(|g| 1.0 - g).sum();
                s[Sense::SeesFoodLeft.index() + side] = food / clear;
                s[Sense::SeesWaterLeft.index() + side] = water;
            }
        }
        if smell > 0.0 {
            let away = WAFTS * smell;
            let [left, right] = [look(0, away), look(1, away)];
            for (side, spot) in [&left, &right].into_iter().enumerate() {
                s[Sense::SmellsFoodLeft.index() + side] = spot.food;
                let damp = if spot.water { 1.0 - WAFTS } else { 0.0 };
                s[Sense::SmellsWaterLeft.index() + side] = flows(smell, side).max(damp);
            }
            // The lie of the land shows in the same spots.
            let steps = away * ASIDE.cos() / self.living_cell(a.cell);
            let slope = |rise: f64| (rise / steps.max(1e-9)).tanh();
            s[Sense::RisesAhead.index()] = slope(0.5 * (left.rank + right.rank) - a.rank);
            s[Sense::RisesRight.index()] = slope(0.5 * (right.rank - left.rank));
        }

        let share = |x: f64, of: f64| (x / of.max(1e-12)).clamp(0.0, 1.0);
        s[Sense::Hunger.index()] = 1.0 - share(a.glycogen, phys.glycogen_capacity);
        s[Sense::Fat.index()] = share(a.fat, phys.fat_capacity);
        s[Sense::Gut.index()] = share(a.gut.iter().sum(), phys.gut_capacity);
        s[Sense::Thirst.index()] = (1.0 - a.water_left(g)).clamp(0.0, 1.0);
        s[Sense::Breathless.index()] = a.out_of_breath();
        s[Sense::Sick.index()] = a.sickness().min(1.0);
        let mild = if g.endothermy >= 0.5 {
            MILD + a.temperature - BODY_TEMPERATURE
        } else {
            g.temp_optimum as f64
        };
        s[Sense::Warmth.index()] = ((here.around.temperature - mild) / FEELS).tanh();
        s[Sense::Edge.index()] = a.edge as u8 as f64;
        s[Sense::Afloat.index()] = (here.around.medium == Medium::Water) as u8 as f64;
        // Water saltier than its own tastes bad.
        s[Sense::WaterHere.index()] = here
            .drinkable
            .or(a.bank)
            .map_or(0.0, |salt| (1.0 - salt / g.fluids as f64).max(-1.0));
        let around = self.on_offer(here, phys, a.position, world);
        let lies: f64 = around.iter().map(|f| f.at_hand).sum();
        s[Sense::FoodHere.index()] = 1.0 - (-lies * LITTER_LIES).exp();
        for k in 0..TASTES {
            s[Sense::Juicy.index() + k] = a.mind.taste[k] as f64;
        }
        for (to, from) in a.mind.senses.iter_mut().zip(s) {
            *to = from as f32;
        }
    }
}
