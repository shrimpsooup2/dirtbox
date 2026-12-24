//! The kinds of ground that a cell offers its plants (design §4.10, stage W3).
//!
//! A cell is hundreds of kilometres wide, and what roots stand in differs
//! within it: ordinary soil, waterlogged ground, salty shores and the shallows
//! of lakes. Every cohort lives in one of these places, and competes for light,
//! water and nutrients only with the plants of the same place. When a lake
//! rises or a bog dries out, the plants there find themselves somewhere else.

use dirtbox_chemistry::Environment;
use dirtbox_grid::CellId;

use crate::dead::Dead;
use crate::plant::PlantGenome;
use crate::vegetation::Cohort;

/// Number of [`Place`]s.
pub const PLACES: usize = 4;

/// Places smaller than this share of a cell hold no plants.
const LEAST_PLACE: f64 = 1.0e-5;
/// Change of a place's size, relative to it, before its plants are counted
/// again as standing elsewhere.
const NOTICED: f64 = 0.02;
/// Plants reach down to lake beds no deeper than this, m: the light ends there.
const DEEPEST_BED: f64 = 4.0;
/// Shores of salt lakes that their salt reaches: ground up to this far above
/// the water, m.
const SALTED_SHORE: f64 = 1.0;
/// Lakes saltier than this salt their shores, g/kg.
const BRACKISH: f64 = 3.0;
/// Salinity at the landward and seaward edges of tidal flats, relative to the
/// sea: rain and rivers freshen one, and the sun dries the other.
const TIDAL_SALT: [f64; 2] = [0.15, 1.2];

/// Where in a cell a plant is rooted.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Place {
    /// Ordinary soil; in sea cells, the shallow sea floor.
    #[default]
    Ground,
    /// Waterlogged ground: marshes, bogs and swamps.
    Marsh,
    /// Tidal flats, and the shores of salt lakes.
    Shore,
    /// The shallow edges of lakes.
    Shallows,
}

impl Place {
    pub const ALL: [Place; PLACES] = [Place::Ground, Place::Marsh, Place::Shore, Place::Shallows];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            Place::Ground => "Open ground",
            Place::Marsh => "Marshes and bogs",
            Place::Shore => "Tidal and salty shores",
            Place::Shallows => "Lake shallows",
        }
    }
}

/// What a cell offers its plants.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Site {
    /// Share of the cell that each place covers. Deep lakes, glaciers and the
    /// deep sea are left over.
    pub shares: [f64; PLACES],
    /// Salinity in each place, from its freshest to its saltiest spot, g/kg.
    pub salt: [[f64; 2]; PLACES],
    /// Depth where the shallows end, m.
    pub depth: f64,
    /// Depth of the soil, m.
    pub soil: f64,
}

impl Site {
    /// A land cell covered in ordinary soil, `soil` m deep.
    pub fn plain(soil: f64) -> Self {
        Self {
            shares: [1.0, 0.0, 0.0, 0.0],
            soil,
            ..Self::default()
        }
    }

    /// Looks over cell `i`, whose marshes and lakes covered these shares of it
    /// over the last year. `sea` is the salinity of the sea off its coast,
    /// g/kg.
    pub fn survey(env: &Environment, i: usize, marsh: f64, lake: f64, sea: f64) -> Self {
        let c = env.climate;
        let cell = i as CellId;
        if env.terrain.is_ocean(cell) {
            let depth = -env.terrain.height_above_sea(cell);
            let shelf = (1.0 - depth / 200.0).clamp(0.0, 1.0);
            let coast = env
                .grid
                .neighbours(cell)
                .iter()
                .any(|&j| !env.terrain.is_ocean(j));
            let salt = c.salt.sea_surface(i) * 1e3;
            return Self {
                shares: [if coast { shelf.max(0.1) } else { shelf }, 0.0, 0.0, 0.0],
                salt: [[salt; 2], [0.0; 2], [0.0; 2], [0.0; 2]],
                ..Self::default()
            };
        }
        let ground = c.salt.ground[i] * 1e3;
        let brine = c.salt.lake_salinity[i] * 1e3;
        let lake = lake.min(1.0);
        let marsh = marsh.min(1.0 - lake);
        let bare = (1.0 - lake - marsh) * (1.0 - c.glaciers.share(i));
        // Shallows: lakes are deepest in the middle, and as much of them lies at
        // every depth down to twice the mean.
        let deepest = 2.0 * c.land.lake_depth(c.geometry(), i);
        let depth = deepest.min(DEEPEST_BED);
        let shallows = if deepest > 0.0 {
            lake * depth / deepest
        } else {
            0.0
        };
        let tidal = c.coasts.flats.get(i).copied().unwrap_or(0.0);
        let salted = if lake > 0.0 && brine > BRACKISH {
            (1.0 - lake) * (SALTED_SHORE / c.land.spread(i).max(SALTED_SHORE))
        } else {
            0.0
        };
        let shore = (tidal + salted).min(bare);
        let shore_salt = if tidal >= salted {
            TIDAL_SALT.map(|x| x * sea)
        } else {
            [ground.min(brine), brine]
        };
        let known = |x: f64| if x < LEAST_PLACE { 0.0 } else { x };
        Self {
            shares: [bare - shore, marsh, shore, shallows].map(known),
            salt: [[ground; 2], [ground; 2], shore_salt, [brine; 2]],
            depth,
            soil: c.land.soil_depth(i),
        }
    }

    /// Whether any place has changed enough to move plants.
    pub fn differs(&self, was: &Self) -> bool {
        (0..PLACES).any(|k| {
            let (a, b) = (self.shares[k], was.shares[k]);
            (a - b).abs() > NOTICED * a.max(b)
        })
    }

    /// Shares of seeds that fall anywhere in the cell, by the place they reach.
    pub fn landing(&self) -> [f64; PLACES] {
        let all: f64 = self.shares.iter().sum();
        if all > 0.0 {
            self.shares.map(|x| x / all)
        } else {
            [1.0, 0.0, 0.0, 0.0]
        }
    }

    /// The same for seeds that water carries: it leaves them at its edges.
    pub fn stranding(&self) -> [f64; PLACES] {
        let mut wet = *self;
        wet.shares[Place::Ground.index()] = 0.0;
        if wet.shares.iter().sum::<f64>() > 0.0 {
            wet.landing()
        } else {
            self.landing()
        }
    }

    /// Share of a place that is fresh enough for a plant, 0–1, and the mean
    /// salinity there, g/kg.
    pub fn room(&self, place: Place, g: &PlantGenome) -> (f64, f64) {
        let [low, high] = self.salt[place.index()];
        // No place is equally salty all over.
        let low = low.min(0.7 * high - 0.5);
        let room = ((g.salt_tolerance as f64 - low) / (high - low)).clamp(0.0, 1.0);
        (room, (low + 0.5 * room * (high - low)).max(0.0))
    }
}

/// Moves a cell's plants after its places changed from `was` to `now`. Those on
/// ground that became another place now stand there, and those under deep water
/// or ice die.
pub(crate) fn resettle(cohorts: &mut Vec<Cohort>, dead: &mut Dead, was: &Site, now: &Site) {
    let change: Vec<f64> = (0..PLACES).map(|k| now.shares[k] - was.shares[k]).collect();
    let gained: f64 = change.iter().map(|x| x.max(0.0)).sum();
    let lost: f64 = change.iter().map(|x| (-x).max(0.0)).sum();
    if lost <= 0.0 {
        return;
    }
    let survive = (gained / lost).min(1.0);
    for k in 0..cohorts.len() {
        let place = cohorts[k].place;
        let p = place.index();
        if change[p] >= 0.0 {
            continue;
        }
        let gone = (-change[p] / was.shares[p]).min(1.0);
        let moving = cohorts[k].part(gone);
        cohorts[k].scale(1.0 - gone);
        for q in Place::ALL {
            let share = change[q.index()].max(0.0) / gained.max(1e-300) * survive;
            if share > 0.0 {
                let mut there = moving.part(share);
                there.place = q;
                cohorts.push(there);
            }
        }
        let rest = moving.part(1.0 - survive);
        dead.fall_in(place, rest.biomass(), rest.nitrogen());
    }
    cohorts.retain(|c| c.biomass() > 0.0);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cohort(place: Place, leaf: f64) -> Cohort {
        Cohort {
            lineage: 0,
            place,
            density: 1.0,
            height: 1.0,
            leaf,
            flesh: 0.0,
            wood: 1.0,
            root: 1.0,
            store: 0.5,
            age: 0.0,
            shielded: 0.0,
            spread: 1.0,
            green: [1.0; 12],
        }
    }

    #[test]
    fn rising_water_moves_plants_without_losing_any_carbon() {
        let was = Site {
            shares: [0.8, 0.2, 0.0, 0.0],
            ..Site::default()
        };
        // A lake takes 40% of the cell, a tenth of it shallow.
        let now = Site {
            shares: [0.5, 0.1, 0.0, 0.1],
            ..Site::default()
        };
        let mut plants = vec![cohort(Place::Ground, 2.0), cohort(Place::Marsh, 1.0)];
        let mut dead = Dead::default();
        let total = |plants: &[Cohort], dead: &Dead| {
            plants.iter().map(Cohort::biomass).sum::<f64>() + dead.carbon()
        };
        let before = total(&plants, &dead);
        resettle(&mut plants, &mut dead, &was, &now);
        assert!((total(&plants, &dead) - before).abs() < 1e-12);
        let left: f64 = plants
            .iter()
            .filter(|c| c.place == Place::Ground)
            .map(|c| c.leaf)
            .sum();
        assert!((left - 2.0 * 0.5 / 0.8).abs() < 1e-12);
        assert!(plants.iter().any(|c| c.place == Place::Shallows));
        assert!(dead.carbon() > 0.0, "most of the drowned die");
    }

    #[test]
    fn salty_ground_has_room_for_tolerant_plants_only() {
        let mut site = Site::plain(1.0);
        let shore = Place::Shore.index();
        site.shares[shore] = 0.1;
        site.salt[shore] = [5.0, 42.0];
        let room = |g: PlantGenome| site.room(Place::Shore, &g).0;
        assert_eq!(room(PlantGenome::grass()), 0.0);
        assert!(room(PlantGenome::reed()) < 0.2);
        assert_eq!(room(PlantGenome::mangrove()), 1.0);
        assert_eq!(site.room(Place::Ground, &PlantGenome::grass()).0, 1.0);
    }
}
