//! A plant year in one cell (design §7.6, §4.10).
//!
//! Litter rots, then the plants of each [`Place`] grow. Light filters down
//! through their canopy and sets what each cohort could fix. Fixing it takes
//! open pores, and open pores lose water, which the roots have to find: in the
//! topsoil, below it, or at the water table. Cohorts whose roots share a layer
//! share the water that enters it each year. What is fixed pays for upkeep
//! first and growth after.

use dirtbox_chemistry::metabolism::{NIT, OM, PHOS, POOLS};
use dirtbox_climate::{CANOPY_BREATHES, ROOTS_COPE, TOPSOIL, table_within};
use dirtbox_core::Rng;
use dirtbox_core::lineage::{LineageId, Lineages};
use dirtbox_planet::stars::{BANDS, OXYGENIC_RED_LIMIT_NM, band_centre, pigment_bands};

use crate::dead::Dead;
use crate::places::{Place, Site};
use crate::plant::PlantGenome;
use crate::vegetation::{COHORTS, Cohort, absorb};
use crate::water::{self, Air, Photosynthesis};

const VEGETATION_DOMAIN: u64 = 0x7EE5;
const SECONDS_PER_YEAR: f64 = 365.25 * 86_400.0;
pub(crate) const MONTH_SECONDS: f64 = SECONDS_PER_YEAR / 12.0;
const MONTH_DAYS: f64 = 365.25 / 12.0;

/// Leaf area per carbon in leaves, m² per mol C (≈ 30 g C per m² of leaf).
pub const SLA: f64 = 0.4;
/// Light extinction coefficient of foliage.
const EXTINCTION: f64 = 0.5;
/// Carbon fixed per joule of usable light absorbed, by leaves that waste none
/// of it (see [`water::c3_yield`]), mol: 0.076 per mol of photons (Ehleringer &
/// Björkman 1977), of which a joule of green light has 4.6 millionths.
const LIGHT_USE: f64 = 3.5e-7;
/// Light at which leaves are half saturated, W m⁻² of usable light; C4 leaves
/// can use twice as much.
const LIGHT_SATURATION: f64 = 120.0;
/// Wood needed per individual: COEF·h^3.5 mol C at Earth gravity.
pub(crate) const WOOD_COEF: f64 = 4.0;
pub(crate) const WOOD_EXPONENT: f64 = 3.5;
/// How much denser the wood of the plants most tolerant of drought is.
const DENSER_WOOD: f64 = 0.5;
/// Weight of a plain plant above ground, leaves and all, per mol of carbon in
/// its wood, kg.
const WOOD_WEIGHS: f64 = 0.05;
/// Crown area per individual among its equals: CROWN·h^1.5 m².
const CROWN: f64 = 1.5;
/// How much more ground crowns can cover where there is room, and how much more
/// each year.
const WIDEST: f64 = 2.5;
const WIDENS: f64 = 0.1;
/// Share of the wood that is in branches, and so grows with the crown.
const BRANCHES: f64 = 0.25;
/// Upkeep at the plant's optimal temperature, per year per mol of tissue
/// (leaves: in full sun).
const LEAF_UPKEEP: f64 = 4.0;
const ROOT_UPKEEP: f64 = 1.5;
const WOOD_UPKEEP: f64 = 0.03;
/// The same for the living cells that store water: a kilogram of them burns
/// 0.9 mol a year, like a potato's.
const FLESH_UPKEEP: f64 = 0.9 / water::FLESH;
/// Extra upkeep per g/kg of salt that a plant can keep out: pumping it back costs
/// a tenth of what a plant burns in water a third as salty as the sea (Munns et
/// al. 2020). Most of the price is water that is harder to get.
const SALT_UPKEEP: f64 = 0.004;
/// Extra carbon burned to build new tissue.
const GROWTH_COST: f64 = 0.25;
/// Carbon per nitrogen in each tissue. What leaves hold water with, and what makes
/// them last, is as poor in nitrogen as wood.
pub const LEAF_CN: f64 = 25.0;
pub(crate) const ROOT_CN: f64 = 40.0;
pub(crate) const WOOD_CN: f64 = 250.0;
const SEED_CN: f64 = 20.0;
/// Phosphorus per nitrogen.
pub const P_PER_N: f64 = 1.0 / 15.0;
/// Sugar burned per mol of nitrogen fixed by root partners.
const FIXATION_COST: f64 = 6.0;
/// Nitrogen pulled back from leaves before they fall.
pub(crate) const RESORPTION: f64 = 0.5;
/// Litter decay per year at 20 °C in moist soil.
pub(crate) const LITTER_DECAY: f64 = 0.6;
const LITTER_DECAY_WATER: f64 = 3.0;
/// Share of the rotting that happens under water, out of reach of the air,
/// where only microbes that need none can live on it: in waterlogged ground
/// and on lake beds.
const DROWNED: f64 = 0.2;
const DROWNED_IN_LAKES: f64 = 0.8;
/// Most of a year's growth that can go into new leaves.
const LEAF_PRIORITY: f64 = 0.7;
/// Plants start breeding at this share of their full height (trees fruit
/// well before they stop growing).
const MATURE_SHARE: f64 = 0.3;
/// Light absorbed by leaf tissue other than the photosynthetic pigments,
/// relative to a pigment's typical absorption.
const LEAF_TISSUE: f64 = 0.15;
/// Phosphorus that roots can weather out of rock, mol m⁻² per plant year.
const ROCK_PHOSPHORUS: f64 = 0.01;
/// Years that leaves live: cheap ones that last for a season, and evergreen
/// ones, at least; fleshy ones live longer.
const SEASON_LEAF_LIFE: f64 = 0.5;
const LEAF_LIFE: f64 = 3.0;
/// Carbon that a leaf needs to last that long, relative to one that lives for a
/// season: leaves that live three times as long weigh about twice as much
/// (Wright et al. 2004).
const LASTING_LEAF: f64 = 1.0;
/// Poisons of the best defended leaves, mol C per mol C of the working leaf
/// (tannins, alkaloids and the like make up a few to twenty percent of leaves).
const POISONS: f64 = 0.1;
/// Share of its fine roots that a plant sheds each year.
const ROOTS_SHED: f64 = 0.5;
/// Fine roots that draw most of the water the leaves can use, mol C per mol C
/// of leaves.
const ROOTS_PER_LEAF: f64 = 0.25;
/// Rooting depth at which half of the root carbon goes into the long roots that
/// lead down, and takes up nothing itself, m.
const LONG_ROOTS: f64 = 5.0;
/// Salt that roots keep out at half the uptake of roots that let it in, g/kg:
/// a mangrove's roots, which bar nine tenths of the sea's salt, conduct less
/// than half the water that other trees' do.
const TIGHT_ROOTS: f64 = 35.0;
/// Depth in waterlogged ground that air reaches from above, m.
const AIR_REACHES: f64 = 0.1;
/// How much of the time each place's ground is without air, 0–1. Tidal flats
/// drain with every ebb.
const SOAKED: [f64; 4] = [0.0, 1.0, 0.7, 1.0];
/// Loss of light per metre of lake water, m⁻¹.
const MURK: f64 = 0.5;
/// Share of the shallows that falls dry often enough for land plants to sprout.
const FALLS_DRY: f64 = 0.1;
/// Density of settled snow, kg m⁻³, and the coldest that it gets beneath deep
/// snow, K.
pub(crate) const SNOW_DENSITY: f64 = 300.0;
const UNDER_SNOW: f64 = 268.0;

/// A cell's weather and water in one month of the planet's year. Flows are per
/// m² of the whole cell.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Month {
    /// Surface temperature, K, and daily mean sunlight at the ground, W m⁻².
    pub temp: f64,
    pub light: f64,
    /// Relative humidity of the air, 0–1.
    pub humidity: f64,
    /// What sunlit leaves with wide open pores would lose to the air, per m² of
    /// land, kg m⁻² s⁻¹.
    pub thirst: f64,
    /// How wet the topsoil and the subsoil are, and how easily roots find
    /// water in them, 0–1.
    pub wet: [f64; 2],
    pub ease: [f64; 2],
    /// Share of the topsoil that isn't frozen.
    pub thawed: f64,
    /// Mean depth of the water table, m.
    pub table: f64,
    /// Water entering the topsoil, the subsoil and the groundwater, what roots
    /// drew from each and what dried off bare ground, kg m⁻² s⁻¹.
    pub entered: [f64; 3],
    pub drawn: [f64; 3],
    pub dried: f64,
    /// Depth of the snow, m.
    pub snow: f64,
    /// Shares of the cell that are waterlogged and under lakes.
    pub marsh: f64,
    pub lake: f64,
    pub seen: bool,
}

impl Month {
    /// Moves the share `f` of the way to `now`.
    pub fn follow(&mut self, now: &Month, f: f64) {
        let toward = |a: &mut f64, b: f64| *a += (b - *a) * f;
        toward(&mut self.temp, now.temp);
        toward(&mut self.light, now.light);
        toward(&mut self.humidity, now.humidity);
        toward(&mut self.thirst, now.thirst);
        for k in 0..2 {
            toward(&mut self.wet[k], now.wet[k]);
            toward(&mut self.ease[k], now.ease[k]);
        }
        toward(&mut self.thawed, now.thawed);
        toward(&mut self.table, now.table);
        for k in 0..3 {
            toward(&mut self.entered[k], now.entered[k]);
            toward(&mut self.drawn[k], now.drawn[k]);
        }
        toward(&mut self.dried, now.dried);
        toward(&mut self.snow, now.snow);
        toward(&mut self.marsh, now.marsh);
        toward(&mut self.lake, now.lake);
    }
}

/// Seeds of one lineage: how many, and the carbon in them, per m² of cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Seeds {
    pub lineage: LineageId,
    /// Where they ripened, or where they land.
    pub place: Place,
    pub count: f64,
    pub carbon: f64,
}

impl Seeds {
    pub fn part(self, share: f64) -> Self {
        Self {
            count: self.count * share,
            carbon: self.carbon * share,
            ..self
        }
    }
}

/// How a cell's plants drew water in a plant year, for the climate.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Draught {
    /// Water that all plants on ordinary soil would draw if roots found it
    /// easily, kg m⁻² of cell per month.
    pub asked: [f64; 12],
    /// The same over the year, times each cohort's shares of roots in the
    /// topsoil and the subsoil, and its share of ground where they reach the
    /// water table.
    pub roots: [f64; 3],
}

/// What happened in one cell during a plant year, per m² of cell.
#[derive(Default)]
pub(crate) struct CellOut {
    /// Net carbon to the air, mol m⁻².
    pub co2: f64,
    /// Nitrogen fixed from N₂, mol m⁻².
    pub n_fixed: f64,
    /// Phosphorus that roots freed from rock, mol m⁻².
    pub from_rock: f64,
    pub gpp: f64,
    pub npp: f64,
    /// Seeds staying in the cell, blown to the neighbours, and washed away.
    pub seeds_local: Vec<Seeds>,
    pub seeds_out: Vec<Seeds>,
    pub seeds_afloat: Vec<Seeds>,
    /// New mutations: (index of the cohort they arise in, genome). A tenth
    /// of that cohort becomes the new lineage.
    pub mutants: Vec<(usize, PlantGenome)>,
    pub draught: Draught,
}

/// Read-only conditions for a plant year.
pub(crate) struct YearContext<'a> {
    pub registry: &'a Lineages<PlantGenome>,
    pub clim: &'a [[Month; 12]],
    pub sites: &'a [Site],
    pub ocean: &'a [bool],
    /// Fresh minerals from the rock, relative to average ground.
    pub minerals: &'a [f64],
    /// Shares of a cell's travelling seeds that cross into another cell, on the
    /// wind or on animals, and afloat: seeds travel kilometres, cells are
    /// hundreds of kilometres wide.
    pub crossing: &'a [f64],
    pub drifting: &'a [f64],
    pub air: Air,
    /// Numerical guard: share of their photosynthesis that the planet's plants
    /// can do in a year without taking more than half the air's CO₂.
    pub co2_left: f64,
    pub uv: f64,
    pub gravity: f64,
    pub mutation: f64,
    /// Plant years per planet year.
    pub lapse: f64,
    pub seed: u64,
    pub tick: u64,
    /// Share of the starlight (top of the atmosphere) reaching the ground in
    /// each band.
    pub bands: [f64; BANDS],
}

pub(crate) fn temperature_fitness(g: &PlantGenome, t: f64) -> f64 {
    let z = (t - g.temp_optimum as f64) / g.temp_tolerance as f64;
    (-0.5 * z * z).exp()
}

pub(crate) fn height_from_wood(wood_per_individual: f64, coef: f64) -> f64 {
    (wood_per_individual.max(0.0) / coef).powf(1.0 / WOOD_EXPONENT)
}

/// Height of a plant that also carries `water` kg in its flesh. A stem holds a
/// load by its thickness, and the wood that takes grows with the root of the
/// weight: that of a plain plant of its height, and that of the water.
fn height_laden(wood_per_individual: f64, coef: f64, water: f64) -> f64 {
    let load = water / WOOD_WEIGHS;
    let wood = wood_per_individual.max(0.0);
    // The positive root of plain² + load·plain = wood², written so that it keeps
    // its digits under a great load.
    let plain = 2.0 * wood * wood / (load + (load * load + 4.0 * wood * wood).sqrt()).max(1e-300);
    height_from_wood(plain, coef)
}

/// Wood that such a plant needs to stand `height` m tall, mol C.
fn wood_laden(height: f64, coef: f64, water: f64) -> f64 {
    let plain = coef * height.powf(WOOD_EXPONENT);
    (plain * (plain + water / WOOD_WEIGHS)).sqrt()
}

/// Wood of a plant whose crown is `spread` times as wide as among its equals,
/// relative to theirs.
fn branching(spread: f64) -> f64 {
    1.0 + BRANCHES * (spread - 1.0)
}

pub(crate) fn crown_area(height: f64) -> f64 {
    CROWN * height.max(0.002).powf(1.5)
}

/// Wood a plant needs per individual, over height^[`WOOD_EXPONENT`]. It grows
/// with gravity, water buoys up what lives in it, and vessels that withstand
/// strong pull are thick-walled.
pub(crate) fn wood_coefficient(g: &PlantGenome, gravity: f64, place: Place, ocean: bool) -> f64 {
    let afloat = ocean || (place == Place::Shallows && g.land < 0.5);
    WOOD_COEF
        * gravity
        * (1.0 + DENSER_WOOD * g.drought_tolerance as f64)
        * if afloat { 0.1 } else { 1.0 }
}

/// Tissue that a plant's leaves need besides the part that works, mol C per
/// mol C: flesh to hold stored water, what makes evergreen leaves tough enough
/// to last, and poisons.
pub(crate) fn flesh_per_leaf(g: &PlantGenome) -> f64 {
    stores_per_leaf(g) + LASTING_LEAF * (1.0 - g.deciduous as f64) + poison_per_leaf(g)
}

/// Poisons in the leaves, mol C per mol C.
pub(crate) fn poison_per_leaf(g: &PlantGenome) -> f64 {
    POISONS * g.toxin as f64
}

/// The part of it that stores water, and so has to be kept alive.
fn stores_per_leaf(g: &PlantGenome) -> f64 {
    water::FLESH * g.succulence as f64 * SLA
}

/// Water that each plant of a cohort carries in its flesh, kg.
fn water_carried(g: &PlantGenome, c: &Cohort) -> f64 {
    let stores = stores_per_leaf(g) / flesh_per_leaf(g).max(1e-12);
    c.flesh * stores / water::FLESH / c.density.max(1e-30)
}

/// Fine roots that a plant keeps for its leaves, mol C per mol C.
fn roots_per_leaf(g: &PlantGenome) -> f64 {
    let (leaf, root, _) = g.allocation();
    root / leaf
}

/// How much a plant's fine roots take up, relative to plain ones of the same
/// weight. Air channels take up room (which matters little where roots stand in water),
/// and roots that keep salt out hold back water and nutrients too.
fn uptake(g: &PlantGenome, place: Place) -> f64 {
    let hollow = if place == Place::Ground {
        0.3 * g.air_channels as f64
    } else {
        0.0
    };
    (1.0 - hollow) / (1.0 + g.salt_tolerance as f64 / TIGHT_ROOTS)
}

/// Share of its leaves that a plant sheds each year when all goes well, in a
/// place where the `season` for cheap leaves takes this share of the year. All
/// of those fall when it ends, and where it doesn't, they wear out.
fn leaf_turnover(g: &PlantGenome, season: f64) -> f64 {
    let d = g.deciduous as f64;
    d * (season / SEASON_LEAF_LIFE).max(1.0) + (1.0 - d) * flesh_turnover(g)
}

/// Sugar that a plant with these leaves and fine roots (mol C) sets aside to
/// replace what it will shed in a year.
fn flush(g: &PlantGenome, season: f64, leaf: f64, root: f64) -> f64 {
    let leaves = leaf_turnover(g, season) + flesh_per_leaf(g) * flesh_turnover(g);
    (leaf * leaves + root * ROOTS_SHED) * (1.0 + GROWTH_COST)
}

fn flesh_turnover(g: &PlantGenome) -> f64 {
    1.0 / (LEAF_LIFE * (1.0 + 0.5 * g.succulence as f64))
}

/// How a plant of some height does in its place.
struct Habit {
    /// Tension its leaves can bear, and the pull of the salt around its
    /// roots, MPa.
    breaks: f64,
    salt: f64,
    /// Share of the place where it can live.
    room: f64,
    /// Share of its leaves above water, and how well they all work there.
    above: f64,
    fit: f64,
    /// How well its roots breathe, 0–1.
    aeration: f64,
    /// Shares of its roots in the topsoil and the subsoil.
    layers: [f64; 2],
}

impl Habit {
    fn of(g: &PlantGenome, site: &Site, place: Place, height: f64, ocean: bool) -> Self {
        let land = g.land as f64;
        let (mut room, salinity) = site.room(place, g);
        let (mut above, mut dim) = (if ocean { 0.0 } else { 1.0 }, 1.0);
        if place == Place::Shallows {
            // Land plants hold their leaves out of the water, so they grow only
            // where they can reach through it.
            let reach = (height / site.depth.max(1e-3)).min(1.0);
            let covers = land * reach + (1.0 - land);
            let water = 0.5 * covers * site.depth;
            room *= covers;
            above = (1.0 - water / height).max(0.0);
            dim = (-MURK * water).exp();
        }
        let sealed = (1.0 - g.air_channels as f64)
            * (1.0 - (-(g.root_depth as f64) / AIR_REACHES).exp())
            * SOAKED[place.index()];
        Self {
            breaks: water::breaking_tension(g),
            salt: water::salt_pull(salinity),
            room,
            above,
            fit: above * land + (1.0 - above) * (1.0 - 0.6 * land) * dim,
            aeration: 1.0 - land * sealed,
            layers: g.root_layers(TOPSOIL.min(site.soil), site.soil),
        }
    }

    /// Shares of the water it wants that it can get from the topsoil, the
    /// subsoil and the water table in some month, held up `lift` MPa above its
    /// roots; and how much of what the ground would give that is.
    fn supply(&self, g: &PlantGenome, place: Place, mo: &Month, lift: f64) -> ([f64; 3], f64) {
        let opening =
            |pull: f64| (1.0 - (pull + self.salt + lift) / self.breaks).max(0.0) * self.aeration;
        if place != Place::Ground {
            // Roots stand in water, unless it is frozen.
            let open = opening(water::soil_pull(1.0));
            return ([0.0, 0.0, mo.thawed * open], open);
        }
        let pull = [self.layers[0] * mo.ease[0], self.layers[1] * mo.ease[1]];
        let reach = pull[0] + pull[1];
        // As the climate has it: roots in moist soil make up for the others, and
        // what the soil can't give, the water table does.
        let met = (reach / ROOTS_COPE).min(1.0);
        let tap = (1.0 - met) * table_within(mo.table, g.root_depth as f64);
        let part = |k: usize| {
            if reach > 0.0 {
                met * pull[k] / reach * opening(water::soil_pull(mo.wet[k]))
            } else {
                0.0
            }
        };
        let from = [part(0), part(1), tap * opening(water::soil_pull(1.0))];
        let given = met + tap;
        let open = from.iter().sum::<f64>() / given.max(1e-12);
        (from, open)
    }
}

/// Light under the crowns of a place, worked out from the tallest plants down.
/// Seedlings live where they find light, and crowns lean towards it, so each
/// cohort's crowns fill open sky before they grow under others (Strigul et al.
/// 2008).
struct Canopy {
    /// Share of the ground that no crown covers.
    sky: f64,
    /// Mean share of the light in each band that comes through the crowns over
    /// the rest; the last entry is for heat.
    below: [f64; BANDS + 1],
}

impl Canopy {
    fn new() -> Self {
        Self {
            sky: 1.0,
            below: [1.0; BANDS + 1],
        }
    }

    /// Adds crowns that cover the share `cover` of the ground and dim each band
    /// by `through`. Returns the share of the light that they stand in.
    fn grow(&mut self, cover: f64, through: &[f64; BANDS + 1]) -> [f64; BANDS + 1] {
        let sunlit = cover.min(self.sky);
        let under = cover - sunlit;
        let covered = 1.0 - self.sky;
        // Guard: rounding can leave a sliver of `under` where all is open.
        let under = under.min(covered);
        self.sky -= sunlit;
        std::array::from_fn(|b| {
            let below = self.below[b];
            let left = below * (covered - under * (1.0 - through[b])) + sunlit * through[b];
            self.below[b] = left / (covered + sunlit).max(1e-300);
            (sunlit + under * below) / cover.max(1e-300)
        })
    }

    /// Mean share of the light in band `b` that reaches the ground.
    fn ground(&self, b: usize) -> f64 {
        self.sky + (1.0 - self.sky) * self.below[b]
    }
}

/// How a canopy with these extinction coefficients and leaf area within its
/// crowns dims each band, and heat.
fn dims(k: &[f64; BANDS], lai: f64) -> [f64; BANDS + 1] {
    std::array::from_fn(|b| (-k.get(b).unwrap_or(&EXTINCTION) * lai).exp())
}

/// A cohort's water through a year, kg per m² of cell.
#[derive(Clone, Copy, Default)]
struct Water {
    /// What its photosynthesis would use, as far as the air takes it through
    /// wide open pores, and what the air would take, each month.
    wanted: [f64; 12],
    most: [f64; 12],
    /// What its leaves lose with their pores closed.
    leaks: [f64; 12],
    /// Shares of that that its roots can get from each store, and how far its
    /// pores open for it.
    from: [[f64; 3]; 12],
    open: [f64; 12],
    /// What it can store.
    holds: f64,
}

/// What came of it.
#[derive(Clone, Copy, Default)]
struct Drunk {
    /// Water used each month, stored water included.
    used: [f64; 12],
    /// Water taken up each month, and over the year from each store.
    taken: [f64; 12],
    drew: [f64; 3],
    /// Months in which its leaves dried out.
    dry: f64,
}

impl Water {
    /// Lives through a year in which each store grants the share `grant` of
    /// what is asked of it.
    fn drink(&self, grant: [f64; 3]) -> Drunk {
        let mut out = Drunk::default();
        let mut reserve = self.holds;
        // The first round finds the reserve that a year ends with.
        for round in 0..2 {
            for m in 0..12 {
                let flow: [f64; 3] = std::array::from_fn(|k| self.from[m][k] * grant[k]);
                let supply: f64 = flow.iter().sum();
                let got = self.wanted[m] * supply;
                let spare = ((self.most[m] - self.wanted[m]) * supply).max(0.0);
                // Closed leaves lose water still.
                let lost = (self.leaks[m] - got).max(0.0);
                let replaced = lost.min(spare);
                let paid = (lost - replaced).min(reserve);
                reserve -= paid;
                let refill = (self.holds - reserve).min(spare - replaced);
                reserve += refill;
                // They stop using what they stored when half is left, and live
                // on the rest with their pores closed.
                let drawn = (self.wanted[m] - got)
                    .min(reserve - 0.5 * self.holds)
                    .max(0.0);
                reserve -= drawn;
                if round == 0 {
                    continue;
                }
                out.used[m] = got + drawn;
                out.taken[m] = got + replaced + refill;
                for (k, part) in flow.iter().enumerate() {
                    out.drew[k] += out.taken[m] * part / supply.max(1e-300);
                }
                if self.leaks[m] > 0.0 {
                    out.dry += (lost - replaced - paid) / self.leaks[m];
                }
            }
        }
        out
    }
}

/// Water that entered each store of the ground and is there for roots to take
/// over a year in which they take `drew` in all, kg m⁻². What more they take
/// from one store never reaches the next.
fn yearly_water(months: &[Month; 12], drew: [f64; 3]) -> [f64; 3] {
    let sum = |of: &dyn Fn(&Month) -> f64| months.iter().map(of).sum::<f64>() * MONTH_SECONDS;
    let entered: [f64; 3] = std::array::from_fn(|k| sum(&|m| m.entered[k]));
    let was: [f64; 3] = std::array::from_fn(|k| sum(&|m| m.drawn[k]));
    let top = (entered[0] - sum(&|m| m.dried)).max(0.0);
    let more = drew[0].min(top) - was[0];
    let sub = (entered[1] - more).max(0.0);
    let more = more + drew[1].min(sub) - was[1];
    [top, sub, (entered[2] - more).max(0.0)]
}

/// One plant year in one cell: litter rots, then the plants of each place grow
/// on its nutrients. `pools` holds those of the soil (or the sea), of
/// waterlogged ground and of the lakes.
pub(crate) fn grow_cell(
    ctx: &YearContext,
    i: usize,
    cohorts: &mut Vec<Cohort>,
    dead: &mut Dead,
    pools: [&mut [f64; POOLS]; 3],
) -> CellOut {
    let mut out = CellOut::default();
    let months = &ctx.clim[i];
    let site = &ctx.sites[i];
    let mean = |of: fn(&Month) -> f64| months.iter().map(of).sum::<f64>() / 12.0;
    let mean_wet = mean(|m| m.wet[0] * m.thawed);

    // Litter rots, returning CO₂ and nutrients.
    let dry_rate = if ctx.ocean[i] {
        LITTER_DECAY_WATER
    } else {
        LITTER_DECAY * mean_wet / (mean_wet + 0.08)
    } * 2f64.powf((mean(|m| m.temp) - 293.15) / 10.0).min(4.0);
    // Nothing rots in frozen ground.
    let warmth = mean(|m| {
        if m.temp < 271.15 {
            0.0
        } else {
            2f64.powf((m.temp - 293.15) / 10.0).min(4.0)
        }
    });
    dead.shift(mean(|m| m.marsh));
    let rotted = dead.rot(dry_rate, warmth);
    out.co2 += rotted.dry + rotted.wet + rotted.under;
    let [soil, marsh, lake] = pools;
    for (pool, carbon, n) in [
        (&mut *soil, 0.0, rotted.dry_n),
        (&mut *marsh, rotted.wet * DROWNED, rotted.wet_n),
        (&mut *lake, rotted.under * DROWNED_IN_LAKES, rotted.under_n),
    ] {
        // What microbes live on goes to them at the pace of their own clock.
        let food = carbon / ctx.lapse;
        pool[OM] += food;
        out.co2 -= food;
        pool[NIT] += n;
        pool[PHOS] += n * P_PER_N;
    }

    let mut rng = Rng::stream(ctx.seed, VEGETATION_DOMAIN, i as u64, ctx.tick);
    let mut all = std::mem::take(cohorts);
    // The shore has its share of the soil's nutrients to itself.
    let shore = site.shares[Place::Shore.index()];
    let apart = shore / (site.shares[Place::Ground.index()] + shore).max(1e-300);
    let mut beach = [0.0; POOLS];
    for x in [NIT, PHOS] {
        beach[x] = soil[x] * apart;
        soil[x] -= beach[x];
    }
    for place in Place::ALL {
        let (mut here, rest): (Vec<_>, Vec<_>) = all.into_iter().partition(|c| c.place == place);
        all = rest;
        let pool = match place {
            Place::Ground => &mut *soil,
            Place::Marsh => &mut *marsh,
            Place::Shore => &mut beach,
            Place::Shallows => &mut *lake,
        };
        grow_cohorts(
            ctx,
            i,
            place,
            &mut here,
            dead,
            pool,
            mean_wet,
            &mut rng,
            cohorts.len(),
            &mut out,
        );
        cohorts.append(&mut here);
    }
    for x in [NIT, PHOS] {
        soil[x] += beach[x];
    }
    out
}

/// A year for the plants of one place: light, water, growth, upkeep, nutrients,
/// height, thinning, litter, death and seeds. `pool` holds the nutrients of the
/// ground they stand in. The cohorts will be numbered from `first` in the cell.
#[allow(clippy::too_many_arguments)]
fn grow_cohorts(
    ctx: &YearContext,
    i: usize,
    place: Place,
    cohorts: &mut Vec<Cohort>,
    dead: &mut Dead,
    pool: &mut [f64; POOLS],
    mean_wet: f64,
    rng: &mut Rng,
    first: usize,
    out: &mut CellOut,
) {
    let months = &ctx.clim[i];
    let ocean = ctx.ocean[i];
    let site = &ctx.sites[i];
    let share = site.shares[place.index()];
    if cohorts.is_empty() {
        return;
    }
    if !ocean && place != Place::Shallows {
        // Roots and their fungi dissolve rock, freeing phosphorus.
        let roots: f64 = cohorts.iter().map(|c| c.root).sum::<f64>() / share.max(1e-9);
        let wet = if place == Place::Ground {
            mean_wet
        } else {
            1.0
        };
        let freed = share * ROCK_PHOSPHORUS * ctx.minerals[i] * (roots / (roots + 5.0)) * wet;
        out.from_rock += freed;
        pool[PHOS] += freed;
    }
    let mut to_litter = |c: f64, n: f64| dead.fall_in(place, c, n);
    let genome = |c: &Cohort| ctx.registry.genome(c.lineage);
    // Nothing lives where there is no room for it.
    cohorts.retain(|c| {
        let lives = share > 0.0 && site.room(place, genome(c)).0 > 1e-3;
        if !lives {
            to_litter(c.biomass(), c.nitrogen());
        }
        lives
    });
    if cohorts.is_empty() {
        return;
    }
    cohorts.sort_by(|a, b| {
        b.height
            .total_cmp(&a.height)
            .then(a.lineage.cmp(&b.lineage))
    });
    let k = cohorts.len();
    let habits: Vec<Habit> = cohorts
        .iter()
        .map(|c| Habit::of(genome(c), site, place, c.height, ocean))
        .collect();

    // --- Water within reach, and leaves on or off -------------------------
    let mut waters = vec![Water::default(); k];
    let mut leaf_on = vec![[1.0f64; 12]; k];
    // Share of the year that is worth having cheap leaves for.
    let mut season = vec![0.0; k];
    for (ci, c) in cohorts.iter().enumerate() {
        let (g, habit, water) = (genome(c), &habits[ci], &mut waters[ci]);
        // Roots that draw water: enough of them for the leaves, not counting
        // those that only lead down.
        let fine = c.root / (1.0 + g.root_depth as f64 / LONG_ROOTS) * uptake(g, place);
        let absorbs = 1.0 - (-fine / (ROOTS_PER_LEAF * c.leaf).max(1e-12)).exp();
        let area = c.leaf * SLA;
        water.holds = water::held(g) * area;
        let leaks = water::leaks(g);
        for (m, mo) in months.iter().enumerate() {
            if !ocean {
                let lift = water::height_pull(c.height, ctx.gravity, mo.thirst);
                let (from, open) = habit.supply(g, place, mo, lift);
                water.from[m] = from.map(|x| x * absorbs);
                water.open[m] = open * absorbs;
            }
            // Deciduous plants drop leaves when a month isn't worth it.
            let got: f64 = if ocean {
                1.0
            } else {
                water.from[m].iter().sum::<f64>() * habit.above + (1.0 - habit.above)
            };
            let good = ((temperature_fitness(g, mo.temp) * got - 0.1) / 0.2).clamp(0.0, 1.0);
            let on = 1.0 - g.deciduous as f64 * (1.0 - good);
            leaf_on[ci][m] = on;
            season[ci] += good / 12.0;
            water.leaks[m] =
                leaks * mo.thirst.max(0.0) * MONTH_SECONDS * area * on * habit.above.min(1.0);
        }
    }

    for (c, on) in cohorts.iter_mut().zip(&leaf_on) {
        c.green = on.map(|x| x as f32);
    }

    // --- Light, month by month --------------------------------------------
    // Foliage sits in crowns: a cohort whose crowns cover a share of the
    // ground packs its leaves into that share, so sparse plants shade
    // themselves and leave gaps for the plants below.
    let crown_cover: Vec<f64> = cohorts
        .iter()
        .zip(&habits)
        .map(|(c, h)| (c.crowns() / share).clamp(1e-9, h.room.max(1e-9)))
        .collect();
    // Carbon that light would fix each month, and what one more mol of leaf
    // carbon would earn at the crown's base.
    let mut fixes = vec![[0.0; 12]; k];
    // Water that all of it would use, and how photosynthesis takes to less.
    let mut thirsts = vec![[(0.0, Photosynthesis::default()); 12]; k];
    let mut gains = vec![[0.0; 12]; k];
    let mut upkeep = vec![0.0; k];
    let mut leaf_cost = vec![0.0; k];
    // Leaf optics, band by band: pigments absorb in their two peaks; leaf
    // tissue absorbs a little of everything. Only pigment absorption drives
    // photosynthesis, and a watt of redder light carries more photons.
    let optics: Vec<([f64; BANDS], [f64; BANDS])> = cohorts
        .iter()
        .map(|c| {
            let absorption = pigment_bands(genome(c).pigment as f64, OXYGENIC_RED_LIMIT_NM);
            let (mut k, mut useful) = ([0.0; BANDS], [0.0; BANDS]);
            for b in 0..BANDS {
                let a = absorption[b].min(1.5);
                k[b] = EXTINCTION * (LEAF_TISSUE + a) / (LEAF_TISSUE + 1.0);
                useful[b] = a / (LEAF_TISSUE + a) * band_centre(b) / 550.0;
            }
            (k, useful)
        })
        .collect();
    let bands = &ctx.bands;
    for (m, mo) in months.iter().enumerate() {
        let light = if ocean { 0.5 * mo.light } else { mo.light };
        let mut canopy = Canopy::new();
        for (ci, c) in cohorts.iter().enumerate() {
            let (g, habit) = (genome(c), &habits[ci]);
            let on = leaf_on[ci][m];
            let area = c.leaf * SLA * on;
            let lai_in_crown = area / share / crown_cover[ci];
            let (k, useful) = &optics[ci];
            // Usable light caught, and usable light on the leaves while the
            // sun is up (about twice the 24-hour mean): on average through the
            // crown, and at its base.
            let (mut caught, mut on_leaves, mut at_base, mut base_gain) = (0.0, 0.0, 0.0, 0.0);
            let through = dims(k, lai_in_crown);
            let stands_in = canopy.grow(crown_cover[ci], &through);
            // Share of the place's heat that its leaves take up.
            let covers = crown_cover[ci] * stands_in[BANDS] * (1.0 - through[BANDS]);
            for b in 0..BANDS {
                let incoming = light * bands[b] * stands_in[b];
                let kl = k[b] * lai_in_crown;
                let through = through[b];
                if incoming <= 0.0 {
                    continue;
                }
                let average = if kl > 1e-6 { (1.0 - through) / kl } else { 1.0 };
                caught += incoming * crown_cover[ci] * (1.0 - through) * useful[b];
                let usable = incoming * useful[b] * k[b] / EXTINCTION;
                on_leaves += 2.0 * usable * average;
                at_base += 2.0 * usable * through;
                base_gain += incoming * k[b] * through * useful[b];
            }
            // Sunlit leaves saturate; shaded ones don't.
            let enough = LIGHT_SATURATION * (1.0 + g.pathways()[1]);
            let saturation = 1.0 / (1.0 + on_leaves / enough);
            let base_saturation = 1.0 / (1.0 + at_base / enough);
            // Carbon per joule of usable light, before saturation and waste.
            let efficiency = MONTH_SECONDS
                * LIGHT_USE
                * temperature_fitness(g, mo.temp)
                * habit.fit
                * (1.0 - 0.3 * g.drought_tolerance as f64);
            let way = Photosynthesis::of(g, &ctx.air, mo.temp, mo.humidity);
            let light_fixes = caught * efficiency * saturation * share;
            let day = light_fixes * way.day;
            // Acid stored overnight, as far as there is room for it.
            let night = (light_fixes * way.night).min(water::night_room(g) * area * MONTH_DAYS);
            // Pores open only as far as the leaves have use for CO₂, and no
            // further than fully.
            let water = &mut waters[ci];
            let wanted = (day * way.day_water + night * way.night_water) * habit.above;
            let most = mo.thirst.max(0.0) * MONTH_SECONDS * CANOPY_BREATHES * covers * share;
            water.wanted[m] = if ocean { wanted } else { wanted.min(most) };
            water.most[m] = most;
            thirsts[ci][m] = (wanted, way);
            fixes[ci][m] = day + night;
            gains[ci][m] = base_gain
                * SLA
                * on
                * efficiency
                * base_saturation
                * if light_fixes > 0.0 {
                    (day + night) / light_fixes
                } else {
                    0.0
                };
            // Respiration acclimates: it is set relative to the temperature the
            // plant is adapted to, and leaves build (and so respire for) only
            // as much photosynthetic machinery as their light can use.
            let q10 = 2f64.powf((mo.temp - g.temp_optimum as f64) / 10.0).min(8.0)
                * (1.0 + SALT_UPKEEP * g.salt_tolerance as f64);
            let capacity = |irradiance: f64| (0.2 + 0.8 * irradiance / LIGHT_SATURATION).min(1.0);
            let root_upkeep = ROOT_UPKEEP * (1.0 + 0.3 * g.air_channels as f64);
            let alive = stores_per_leaf(g) / flesh_per_leaf(g).max(1e-12);
            upkeep[ci] += (c.leaf * LEAF_UPKEEP * capacity(on_leaves) * on.max(0.1)
                + c.root * root_upkeep
                + c.flesh * alive * FLESH_UPKEEP
                + c.wood * WOOD_UPKEEP)
                * q10
                / 12.0;
            leaf_cost[ci] += (LEAF_UPKEEP * capacity(at_base) * on.max(0.1)
                + stores_per_leaf(g) * FLESH_UPKEEP
                + roots_per_leaf(g) * root_upkeep)
                * q10
                / 12.0;
        }
    }

    // --- Water: roots in the same layer share what enters it --------------
    let mut drunk: Vec<Drunk> = waters.iter().map(|w| w.drink([1.0; 3])).collect();
    // Share of each cohort's water that is its part of what is shared out.
    let mut rationed = vec![0.0; k];
    if place == Place::Ground && !ocean {
        let asked: Vec<[f64; 3]> = drunk.iter().map(|d| d.drew).collect();
        let total = std::array::from_fn(|l| asked.iter().map(|a| a[l]).sum::<f64>());
        let water = yearly_water(months, total);
        let mut grants = vec![[1.0; 3]; k];
        for l in 0..3 {
            let wanted: Vec<f64> = asked.iter().map(|a| a[l]).collect();
            // More roots in a layer win a bigger share of it.
            let claims: Vec<f64> = cohorts
                .iter()
                .zip(&habits)
                .map(|(c, h)| {
                    let g = genome(c);
                    let depth = g.root_depth as f64;
                    let there = if l < 2 {
                        h.layers[l]
                    } else {
                        1.0 - h.layers[0] - h.layers[1] + 0.05
                    };
                    c.root / (1.0 + depth / LONG_ROOTS) * uptake(g, place) * there
                })
                .collect();
            for (ci, part) in water::ration(&wanted, &claims, water[l] * share)
                .into_iter()
                .enumerate()
            {
                grants[ci][l] = part;
            }
        }
        let table = months.iter().map(|m| m.table).sum::<f64>() / 12.0;
        for (ci, c) in cohorts.iter().enumerate() {
            // What the plants would draw, given the soil's say: the climate
            // works out what the soil gives.
            let mut year = 0.0;
            for m in 0..12 {
                let w = &waters[ci];
                let supply: f64 = w.from[m].iter().sum();
                let asks = drunk[ci].taken[m] * w.open[m] / supply.max(1e-12);
                out.draught.asked[m] += asks;
                year += asks;
            }
            let [top, sub] = habits[ci].layers;
            let tap = table_within(table, genome(c).root_depth as f64);
            for (sum, part) in out.draught.roots.iter_mut().zip([top, sub, tap]) {
                *sum += year * part;
            }
            drunk[ci] = waters[ci].drink(grants[ci]);
            let drew = &drunk[ci].drew;
            let short = |l: usize| if grants[ci][l] < 1.0 { drew[l] } else { 0.0 };
            rationed[ci] = (0..3).map(short).sum::<f64>() / drew.iter().sum::<f64>().max(1e-300);
        }
    }
    let mut gpp = vec![0.0; k];
    let mut leaf_gain = vec![0.0; k];
    for ci in 0..k {
        for m in 0..12 {
            let (wanted, way) = &thirsts[ci][m];
            let (mut watered, mut worth) = (1.0, 1.0);
            if *wanted > 0.0 && !ocean {
                let water = drunk[ci].used[m] / wanted;
                watered = way.keeps(water);
                // Where the year's water is shared out, more leaves bring no
                // more of it: what a tenth more would fix on the same water.
                let same = (1.1 * way.keeps(water / 1.1) - watered) / 0.1;
                worth = watered + rationed[ci] * (same - watered);
            }
            gpp[ci] += fixes[ci][m] * watered;
            leaf_gain[ci] += gains[ci][m] * worth;
        }
    }
    // A leaf and the roots that feed it also have to be replaced when they fall.
    for (ci, c) in cohorts.iter().enumerate() {
        let g = genome(c);
        leaf_cost[ci] += (leaf_turnover(g, season[ci])
            + flesh_per_leaf(g) * flesh_turnover(g)
            + roots_per_leaf(g) * ROOTS_SHED)
            * (1.0 + GROWTH_COST);
    }
    gpp.iter_mut().for_each(|x| *x *= ctx.co2_left);

    // --- Carbon balance and potential growth -----------------------------
    let mut grow = vec![(0.0, 0.0, 0.0, 0.0); k]; // leaf, root, wood, seeds
    let mut spread = vec![0.0; k]; // new individuals (clonal spread), m⁻²
    let mut fixing = vec![0.0; k];
    for (ci, c) in cohorts.iter_mut().enumerate() {
        let g = ctx.registry.genome(c.lineage);
        out.gpp += gpp[ci];
        out.co2 -= gpp[ci];
        let net = gpp[ci] - upkeep[ci];
        out.co2 += upkeep[ci];
        out.npp += net;
        c.store += net;
        if c.store < 0.0 {
            // Starving: burn tissue for the deficit; some plants die.
            let deficit = -c.store;
            c.store = 0.0;
            let tissue = c.tissue();
            let f = (1.5 * deficit / tissue.max(1e-30)).min(1.0);
            let burned = deficit.min(tissue);
            let n0 = c.nitrogen();
            let keep = 1.0 - burned / tissue.max(1e-30);
            c.leaf *= keep;
            c.flesh *= keep;
            c.wood *= keep;
            c.root *= keep;
            // Upkeep it couldn't pay was never respired.
            out.co2 -= deficit - burned;
            pool[NIT] += n0 - c.nitrogen();
            pool[PHOS] += (n0 - c.nitrogen()) * P_PER_N;
            to_litter(c.tissue() * f, c.nitrogen() * f);
            c.scale(1.0 - f);
        }
        let target = flush(g, season[ci], c.leaf, c.root);
        let spare = (c.store - target).max(0.0);
        if spare <= 0.0 {
            continue;
        }
        let build = spare / (1.0 + GROWTH_COST);
        let mature = c.height >= MATURE_SHARE * g.max_height as f64;
        let seeds = if mature {
            g.seed_share as f64 * build
        } else {
            0.0
        };
        let (fl, fr, fw) = g.allocation();
        // New leaves come with the flesh that waters them.
        let fleshy = 1.0 + flesh_per_leaf(g);
        let tissue = build - seeds;
        // Leaves first, up to the canopy depth where the lowest leaf just
        // pays for its keep: light fades as e^(−k·LAI), so that depth lies
        // ln(gain/cost)/k below the current base of the crown.
        let deeper = if leaf_gain[ci] > leaf_cost[ci] {
            (leaf_gain[ci] / leaf_cost[ci]).ln() / EXTINCTION
        } else {
            0.0
        };
        let wanted_leaf = deeper * crown_cover[ci] * share / SLA;
        let mut leaf = wanted_leaf.min(tissue * LEAF_PRIORITY / fleshy);
        // Roots keep pace with leaves in the plant's own balance (water and
        // nutrients for the foliage)...
        let wanted_root = (roots_per_leaf(g) * (c.leaf + leaf) - c.root).max(0.0);
        let mut root = wanted_root.min(tissue - leaf * fleshy);
        // ...and the rest builds wood, in the genome's proportion to further
        // leaves and the roots to feed them, while those pay.
        let rest = tissue - leaf * fleshy - root;
        let mut wood = rest * fw;
        if leaf_gain[ci] > leaf_cost[ci] {
            leaf += rest * fl / fleshy;
            root += rest * fr;
        }
        let spill = tissue - leaf * fleshy - root - wood;
        // Beyond full height, wood isn't needed: put it into seeds or roots.
        let coef = wood_coefficient(g, ctx.gravity, place, ocean) * branching(c.spread);
        let full = c.density * wood_laden(g.max_height as f64, coef, water_carried(g, c));
        let wood_room = (full - c.wood).max(0.0);
        let mut extra = (wood + spill - wood_room).max(0.0);
        wood = (wood + spill).min(wood_room);
        // Full-grown plants fill gaps around them by branching or sending
        // out new shoots, until their crowns close.
        let whole = c.leaf * fleshy + c.wood + c.root;
        let per_individual = whole / c.density.max(1e-30);
        let gaps = c.density * (share * habits[ci].room / c.crowns().max(1e-300) - 1.0).max(0.0);
        if extra > 0.0 && gaps > 0.0 && per_individual > 0.0 {
            let clonal = extra.min(gaps * per_individual);
            let f = clonal / whole.max(1e-30);
            leaf += c.leaf * f;
            root += c.root * f;
            wood += c.wood * f;
            spread[ci] = c.density * f;
            extra -= clonal;
        }
        let mut seeds = seeds;
        if mature {
            seeds += extra;
        } else {
            root += extra;
        }
        // Every new leaf and root also needs sugar set aside to replace it.
        let costs = (leaf * fleshy + root + wood + seeds) * (1.0 + GROWTH_COST);
        let affords = spare / (costs + flush(g, season[ci], leaf, root)).max(1e-300);
        let part = affords.min(1.0);
        spread[ci] *= part;
        grow[ci] = (leaf.max(0.0) * part, root * part, wood * part, seeds * part);
        fixing[ci] = g.nitrogen_fixing as f64;
    }

    // --- Nutrients: roots share the soil's N and P ------------------------
    let fleshy: Vec<f64> = cohorts.iter().map(|c| flesh_per_leaf(genome(c))).collect();
    let need_n: Vec<f64> = grow
        .iter()
        .zip(&fleshy)
        .map(|(&(l, r, w, s), f)| l / LEAF_CN + r / ROOT_CN + (w + l * f) / WOOD_CN + s / SEED_CN)
        .collect();
    // Nutrients lie mostly near the surface, out of reach of deep roots.
    let feeding: Vec<f64> = cohorts
        .iter()
        .zip(&habits)
        .map(|(c, h)| {
            let near = if place == Place::Ground && !ocean {
                h.layers[0]
            } else {
                1.0
            };
            c.root * uptake(genome(c), place) * (0.3 + 0.7 * near)
        })
        .collect();
    let roots = feeding.iter().sum::<f64>().max(1e-30);
    let avail_n = pool[NIT].max(0.0) * 0.9;
    let avail_p = pool[PHOS].max(0.0) * 0.9;
    for (ci, c) in cohorts.iter_mut().enumerate() {
        let (l, r, w, s) = grow[ci];
        let flesh = l * fleshy[ci];
        let built = l + flesh + r + w + s;
        if built <= 0.0 {
            continue;
        }
        let part = feeding[ci] / roots;
        let n_from_soil = (need_n[ci] * (1.0 - fixing[ci])).min(avail_n * part);
        let n_ratio = if need_n[ci] > 0.0 {
            ((n_from_soil + need_n[ci] * fixing[ci]) / need_n[ci]).min(1.0)
        } else {
            1.0
        };
        let p_need = need_n[ci] * P_PER_N;
        let p_ratio = if p_need > 0.0 {
            (avail_p * part / p_need).min(1.0)
        } else {
            1.0
        };
        let ratio = n_ratio.min(p_ratio);
        let fixed_share = 1.0 - (n_from_soil / (need_n[ci] * ratio).max(1e-30)).min(1.0);
        let full_cost =
            built * ratio * (1.0 + GROWTH_COST) + need_n[ci] * ratio * fixed_share * FIXATION_COST;
        // Fixing nitrogen can cost more sugar than is spare: grow less.
        let ratio = if full_cost > c.store {
            ratio * c.store / full_cost
        } else {
            ratio
        };
        let (l, r, w, s) = (l * ratio, r * ratio, w * ratio, s * ratio);
        let (flesh, built) = (flesh * ratio, built * ratio);
        let n_used = need_n[ci] * ratio;
        let fixed = n_used * fixed_share;
        let soil_n = n_used - fixed;
        let cost = built * (1.0 + GROWTH_COST) + fixed * FIXATION_COST;
        c.store -= cost;
        out.co2 += cost - built;
        pool[NIT] -= soil_n;
        pool[PHOS] -= n_used * P_PER_N;
        out.n_fixed += fixed;
        c.leaf += l;
        c.flesh += flesh;
        c.root += r;
        c.wood += w;
        c.density += spread[ci] * ratio;
        // Unspendable sugar beyond twice the reserve target is respired.
        let g = ctx.registry.genome(c.lineage);
        let cap = 2.0 * flush(g, season[ci], c.leaf, c.root) + 0.01;
        if c.store > cap {
            out.co2 += c.store - cap;
            c.store = cap;
        }
        if s > 0.0 {
            let g = genome(c);
            let seeds = Seeds {
                lineage: c.lineage,
                place,
                count: s / g.seed_mass as f64,
                carbon: s,
            };
            // Seeds shed over water float off with it. Seed N travels with the
            // seeds (SEED_CN), as carbon below.
            let over_water = ocean || place != Place::Ground;
            let afloat = if over_water {
                g.buoyancy as f64 * ctx.drifting[i]
            } else {
                0.0
            };
            let away = (1.0 - afloat) * g.dispersal as f64 * ctx.crossing[i];
            out.seeds_afloat.push(seeds.part(afloat));
            out.seeds_out.push(seeds.part(away));
            out.seeds_local.push(seeds.part(1.0 - afloat - away));
        }
    }

    // --- Height, thinning, turnover and death -----------------------------
    let coldest = months.iter().map(|m| m.temp).fold(f64::MAX, f64::min) - 5.0;
    let snow = months
        .iter()
        .filter(|m| m.temp < 271.15)
        .map(|m| m.snow)
        .fold(f64::MAX, f64::min);
    // Ground under the crowns of taller plants.
    let mut shaded = 0.0;
    for (ci, c) in cohorts.iter_mut().enumerate() {
        let g = ctx.registry.genome(c.lineage);
        let habit = &habits[ci];
        c.age += 1.0;
        let (room, tallest) = (share * habit.room, (g.max_height as f64).max(0.002));
        if c.density > 0.0 {
            let coef = wood_coefficient(g, ctx.gravity, place, ocean);
            let (wood, water) = (c.wood / c.density, water_carried(g, c));
            let stands = |spread: f64| {
                height_laden(wood, coef * branching(spread), water).clamp(0.002, tallest)
            };
            // Crowns reach into the gaps between them, as fast as new wood
            // allows without losing height.
            let before = c.height;
            c.height = stands(c.spread);
            let gaps = (room - shaded) / (c.density * crown_area(c.height));
            let grown = (c.height / before).powf(WOOD_EXPONENT);
            let affords = 1.0 + (branching(c.spread) * grown - 1.0) / BRANCHES;
            let wider = gaps.min(affords).min(c.spread + WIDENS).min(WIDEST);
            if wider > c.spread {
                c.spread = wider;
                c.height = stands(wider);
            }
        }
        // They can't overlap more than the ground allows: they draw in, and
        // then the weakest go under.
        let cover = c.crowns() / room;
        if cover > 1.0 {
            let narrower = (c.spread / cover).max(1.0);
            let f = 1.0 - c.spread / (narrower * cover);
            c.spread = narrower;
            to_litter(c.biomass() * f, c.nitrogen() * f);
            c.scale(1.0 - f);
        }
        shaded += c.crowns();
        // Leaves, roots and twigs turn over.
        let d = g.deciduous as f64;
        let mut leaf_loss = leaf_turnover(g, season[ci]);
        // Snow shelters what it buries.
        let buried = if snow < f64::MAX {
            (snow / c.height).min(1.0)
        } else {
            0.0
        };
        let felt = coldest + buried * (UNDER_SNOW - coldest).max(0.0);
        let frost = (273.15 - g.frost_hardiness as f64) - felt;
        if frost > 0.0 {
            leaf_loss += (0.1 * frost).min(1.0) * (1.0 - d);
        }
        // Leaves that have lost their last water die.
        let dried = 0.5 * drunk[ci].dry;
        leaf_loss += dried;
        let flesh_drop = c.flesh * (flesh_turnover(g) + dried).min(1.0);
        let root_drop = c.root * ROOTS_SHED;
        let wood_drop = c.wood * (1.0 - (-0.02f64).exp());
        c.wood -= wood_drop;
        to_litter(wood_drop, wood_drop / WOOD_CN);
        // Where leaves wear out within the year, more than one set of them
        // falls, each as far as the last was replaced.
        let mut sets = leaf_loss;
        while sets > 0.0 {
            let whole = sets == leaf_loss;
            let leaf_drop = c.leaf * sets.min(1.0);
            let (flesh_drop, root_drop) = if whole {
                (flesh_drop, root_drop)
            } else {
                (0.0, 0.0)
            };
            sets -= 1.0;
            c.leaf -= leaf_drop;
            c.flesh -= flesh_drop;
            c.root -= root_drop;
            let resorbed = leaf_drop / LEAF_CN * RESORPTION;
            pool[NIT] += resorbed;
            pool[PHOS] += resorbed * P_PER_N;
            // Fallen leaves, their flesh, and the fine roots that serve them are
            // replaced together from reserves (next spring's flush for deciduous
            // plants), as far as sugar and nutrients allow.
            let roots_lost =
                (roots_per_leaf(g) * (c.leaf + leaf_drop) - c.root).clamp(0.0, root_drop);
            let flesh_lost =
                (flesh_per_leaf(g) * (c.leaf + leaf_drop) - c.flesh).clamp(0.0, flesh_drop);
            let shed = leaf_drop + roots_lost + flesh_lost;
            let shed_n = leaf_drop / LEAF_CN + roots_lost / ROOT_CN + flesh_lost / WOOD_CN;
            let regrow = (c.store / (shed * (1.0 + GROWTH_COST)).max(1e-300))
                .min(pool[NIT] * 0.9 / shed_n.max(1e-300))
                .min(pool[PHOS] * 0.9 / (shed_n * P_PER_N).max(1e-300))
                .clamp(0.0, 1.0);
            c.leaf += leaf_drop * regrow;
            c.root += roots_lost * regrow;
            c.flesh += flesh_lost * regrow;
            c.store -= shed * regrow * (1.0 + GROWTH_COST);
            out.co2 += shed * regrow * GROWTH_COST;
            pool[NIT] -= shed_n * regrow;
            pool[PHOS] -= shed_n * regrow * P_PER_N;
            to_litter(
                leaf_drop + flesh_drop + root_drop,
                leaf_drop / LEAF_CN * (1.0 - RESORPTION)
                    + root_drop / ROOT_CN
                    + flesh_drop / WOOD_CN,
            );
        }
        // Deaths.
        let woody = c.wood / c.biomass().max(1e-30);
        let mut mortality = 0.01 + 1.0 / (4.0 + 15.0 * g.max_height as f64);
        if frost > 0.0 {
            mortality += 0.08 * frost * woody;
        }
        if ocean {
            mortality += 0.3 * g.land as f64;
        } else {
            mortality += 4.0 * ctx.uv + 0.8 * habit.above * (1.0 - g.land as f64).powi(2);
        }
        // Roots without air rot away.
        mortality += 0.5 * (1.0 - habit.aeration).powi(2);
        let f = 1.0 - (-mortality).exp();
        to_litter(c.biomass() * f, c.nitrogen() * f);
        c.scale(1.0 - f);
    }
    cohorts.retain(|c| c.density > 1e-12 && c.biomass() > 1e-12);

    // --- Mutation: now and then, part of a breeding population differs ----
    let p = (1.0 - (-ctx.mutation).exp()).min(1.0);
    for (ci, c) in cohorts.iter_mut().enumerate() {
        c.shielded = (c.shielded - 1.0).max(0.0);
        let g = ctx.registry.genome(c.lineage);
        if c.height >= MATURE_SHARE * g.max_height as f64 && rng.chance(p) {
            out.mutants.push((first + ci, g.mutant(rng)));
        }
    }
}

/// Seeds landing in a cell sprout where they find light and a place and climate
/// they can live in; the rest rot.
pub(crate) fn sow(
    ctx: &YearContext,
    i: usize,
    cohorts: &mut Vec<Cohort>,
    dead: &mut Dead,
    seeds: Vec<Seeds>,
) {
    let (site, ocean) = (&ctx.sites[i], ctx.ocean[i]);
    // Light reaching the ground of each place through every layer of crowns,
    // band by band.
    let mut ground = std::array::from_fn::<_, 4, _>(|_| Canopy::new());
    if !seeds.is_empty() {
        cohorts.sort_by(|a, b| {
            b.height
                .total_cmp(&a.height)
                .then(a.lineage.cmp(&b.lineage))
        });
        for c in cohorts.iter() {
            let g = ctx.registry.genome(c.lineage);
            let absorption = pigment_bands(g.pigment as f64, OXYGENIC_RED_LIMIT_NM);
            let share = site.shares[c.place.index()].max(1e-9);
            let cover = (c.crowns() / share).clamp(1e-9, 1.0);
            let lai_in_crown = c.leaf * SLA / share / cover;
            let k: [f64; BANDS] = std::array::from_fn(|b| {
                EXTINCTION * (LEAF_TISSUE + absorption[b].min(1.5)) / (LEAF_TISSUE + 1.0)
            });
            ground[c.place.index()].grow(cover, &dims(&k, lai_in_crown));
        }
    }
    for s in seeds {
        let (count, carbon, place) = (s.count, s.carbon, s.place);
        if count <= 0.0 || carbon <= 0.0 {
            continue;
        }
        let g = ctx.registry.genome(s.lineage);
        let seed_n = carbon / SEED_CN;
        let coef = wood_coefficient(g, ctx.gravity, place, ocean);
        let per = (g.seed_mass as f64 * 0.15).max(1e-12);
        let h0 = height_from_wood(per, coef).clamp(0.002, (g.max_height as f64).max(0.002));
        let habit = Habit::of(g, site, place, h0, ocean);
        // A seedling's roots don't go deep yet.
        let young = Habit {
            layers: {
                let mut shallow = g.clone();
                shallow.root_depth = g.root_depth.min(TOPSOIL as f32);
                shallow.root_layers(TOPSOIL.min(site.soil), site.soil)
            },
            ..habit
        };
        let fit: f64 = ctx.clim[i]
            .iter()
            .map(|m| {
                let watered = if ocean || young.above <= 0.0 {
                    1.0
                } else {
                    young.supply(g, place, m, 0.0).0.iter().sum()
                };
                temperature_fitness(g, m.temp) * watered
            })
            .sum::<f64>()
            / 12.0;
        let land = g.land as f64;
        let (in_air, in_water) = (land * land, 1.0 - land);
        let suits = if ocean {
            in_water
        } else if place == Place::Shallows {
            in_water + FALLS_DRY * in_air
        } else {
            in_air
        };
        let shade = g.seed_mass as f64 / (g.seed_mass as f64 + 1e-3);
        // Share of the light this seedling could use that gets through.
        let absorption = pigment_bands(g.pigment as f64, OXYGENIC_RED_LIMIT_NM);
        let response: Vec<f64> = (0..BANDS)
            .map(|b| ctx.bands[b] * absorption[b] * band_centre(b) / 550.0)
            .collect();
        let light = (0..BANDS)
            .map(|b| response[b] * ground[place.index()].ground(b))
            .sum::<f64>()
            / response.iter().sum::<f64>().max(1e-12);
        let p = if site.shares[place.index()] > 0.0 {
            0.05 * fit
                * suits
                * young.aeration
                * site.room(place, g).0
                * (light + (1.0 - light) * shade)
                * (1.0 - 0.4 * g.buoyancy as f64)
        } else {
            0.0
        };
        // Crowding is left to shade and self-thinning.
        let recruits = count * p;
        let established = (recruits * g.seed_mass as f64 * 0.8).min(carbon);
        if established <= 0.0 {
            dead.fall_in(place, carbon, seed_n);
            continue;
        }
        let mut cohort = Cohort::seedlings(s.lineage, g, place, established);
        cohort.density = recruits;
        cohort.height = h0;
        // Seeds are richer in N than seedlings: the rest goes to the litter.
        dead.fall_in(
            place,
            carbon - established,
            seed_n - cohort.nitrogen().min(seed_n),
        );
        let mut there = cohorts.iter_mut().filter(|c| c.place == place);
        if let Some(existing) = there.find(|c| c.lineage == s.lineage && c.height < 2.0 * h0) {
            absorb(existing, cohort);
            continue;
        }
        let there = || cohorts.iter().filter(|c| c.place == place);
        if there().count() < COHORTS || there().any(|c| c.lineage == s.lineage) {
            cohorts.push(cohort);
        } else {
            // A newcomer with nowhere to take root.
            dead.fall_in(place, established, cohort.nitrogen());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plant::GrowthForm;
    use dirtbox_planet::stars::Spectrum;

    /// The same weather all year, over soil that is `wet` (0–1).
    fn climate(temp: f64, wet: f64, light: f64) -> [Month; 12] {
        // Water passes through wet soil and hardly gets beyond the top of dry
        // soil; the air is moist where the ground is.
        let rain = 5.0e-5 * wet;
        [Month {
            temp,
            light,
            humidity: 0.4 + 0.4 * wet,
            thirst: 5.0e-5,
            wet: [wet; 2],
            ease: [(2.0 * wet).min(1.0); 2],
            thawed: 1.0,
            table: 10.0,
            entered: [rain, 0.5 * rain, 0.2 * rain],
            seen: true,
            ..Month::default()
        }; 12]
    }

    struct Plot {
        registry: Lineages<PlantGenome>,
        clim: Vec<[Month; 12]>,
        site: Site,
        cohorts: Vec<Cohort>,
        dead: Dead,
        pools: [[f64; POOLS]; 3],
        co2: f64,
    }

    impl Plot {
        fn new(genomes: &[PlantGenome], months: [Month; 12]) -> Self {
            Self::on(Site::plain(1.5), genomes, months)
        }

        fn on(site: Site, genomes: &[PlantGenome], months: [Month; 12]) -> Self {
            let mut registry = Lineages::default();
            let mut cohorts = Vec::new();
            for g in genomes {
                let id = registry.insert(g.clone(), None, 0.0);
                for place in Place::ALL {
                    let share = site.shares[place.index()];
                    if share > 0.0 {
                        cohorts.push(Cohort::seedlings(id, g, place, 0.1 * share));
                    }
                }
            }
            let mut pools = [[0.0; POOLS]; 3];
            for (pool, share) in pools.iter_mut().zip([
                site.shares[0] + site.shares[2],
                site.shares[1],
                site.shares[3],
            ]) {
                pool[NIT] = 5.0 * share;
                pool[PHOS] = 0.5 * share;
            }
            Plot {
                registry,
                clim: vec![months],
                site,
                cohorts,
                dead: Dead::default(),
                pools,
                co2: 0.0,
            }
        }

        fn carbon(&self) -> f64 {
            self.cohorts.iter().map(Cohort::biomass).sum::<f64>()
                + self.dead.carbon()
                + self.pools.iter().map(|p| p[OM]).sum::<f64>()
        }

        fn nitrogen(&self) -> f64 {
            self.cohorts.iter().map(Cohort::nitrogen).sum::<f64>()
                + self.dead.nitrogen()
                + self.pools.iter().map(|p| p[NIT]).sum::<f64>()
        }

        fn run(&mut self, years: u64) {
            for tick in 0..years {
                let sites = [self.site];
                let ctx = YearContext {
                    registry: &self.registry,
                    clim: &self.clim,
                    sites: &sites,
                    ocean: &[false],
                    minerals: &[1.0],
                    crossing: &[1.0],
                    drifting: &[1.0],
                    air: Air {
                        co2: 4e-4,
                        o2: 0.21,
                        pressure: 1.0e5,
                    },
                    co2_left: 1.0,
                    uv: 0.0,
                    gravity: 1.0,
                    mutation: 0.0,
                    lapse: 1.0,
                    seed: 1,
                    tick,
                    bands: Spectrum::sunlight().surface,
                };
                let [soil, marsh, lake] = &mut self.pools;
                let out = grow_cell(
                    &ctx,
                    0,
                    &mut self.cohorts,
                    &mut self.dead,
                    [soil, marsh, lake],
                );
                self.co2 += out.co2;
                let seeds = [out.seeds_local, out.seeds_out, out.seeds_afloat].concat();
                sow(&ctx, 0, &mut self.cohorts, &mut self.dead, seeds);
            }
        }

        fn sum(&self, of: impl Fn(&Cohort, &PlantGenome) -> f64) -> f64 {
            self.cohorts
                .iter()
                .map(|c| of(c, self.registry.genome(c.lineage)))
                .sum()
        }

        fn lai(&self) -> f64 {
            self.sum(|c, _| c.leaf * SLA)
        }

        /// Biomass of the `k`-th genome planted, in a place.
        fn of(&self, k: u32, place: Place) -> f64 {
            self.sum(|c, _| {
                if c.lineage == k && c.place == place {
                    c.biomass()
                } else {
                    0.0
                }
            })
        }
    }

    #[test]
    fn plants_grow_in_a_kind_climate_and_carbon_balances() {
        let site = Site {
            shares: [0.6, 0.2, 0.1, 0.1],
            salt: [[0.5; 2], [0.5; 2], [5.0, 40.0], [0.5; 2]],
            depth: 2.0,
            soil: 1.5,
        };
        let mut p = Plot::on(site, &PlantGenome::modern(), climate(295.0, 0.8, 100.0));
        let (c0, n0) = (p.carbon(), p.nitrogen());
        p.run(40);
        assert!(p.lai() > 1.0, "grassland should close: LAI {}", p.lai());
        let c1 = p.carbon();
        assert!(
            (c1 + p.co2 - c0).abs() < 1e-9 * c1.max(1.0),
            "carbon {c0} → {c1}, air {}",
            p.co2
        );
        let n1 = p.nitrogen();
        // The moss fixes nitrogen of its own.
        assert!(n1 >= n0 * (1.0 - 1e-9), "nitrogen {n0} → {n1}");
        let mut p = Plot::on(site, &[PlantGenome::grass()], climate(295.0, 0.8, 100.0));
        let n0 = p.nitrogen();
        p.run(40);
        let n1 = p.nitrogen();
        assert!((n1 - n0).abs() < 1e-9 * n0, "nitrogen {n0} → {n1}");
    }

    #[test]
    fn deserts_and_frozen_ground_stay_bare() {
        let grass = [PlantGenome::grass()];
        let mut wet = Plot::new(&grass, climate(295.0, 0.8, 100.0));
        let mut dry = Plot::new(&grass, climate(300.0, 0.03, 120.0));
        let mut ice = Plot::new(&grass, climate(245.0, 0.1, 40.0));
        for p in [&mut wet, &mut dry, &mut ice] {
            p.run(30);
        }
        assert!(
            dry.lai() < 0.1 * wet.lai(),
            "desert {} vs wet {}",
            dry.lai(),
            wet.lai()
        );
        assert!(ice.lai() < 0.05 * wet.lai());
    }

    #[test]
    fn trees_overtop_grass_where_both_can_grow() {
        let mut p = Plot::new(
            &[PlantGenome::grass(), PlantGenome::tree()],
            climate(297.0, 0.9, 110.0),
        );
        p.run(150);
        let by = |form: GrowthForm| p.sum(|c, g| if g.form() == form { c.biomass() } else { 0.0 });
        assert!(
            by(GrowthForm::Tree) > by(GrowthForm::Herb),
            "trees {} grass {}",
            by(GrowthForm::Tree),
            by(GrowthForm::Herb)
        );
        let tallest = p.cohorts.iter().map(|c| c.height).fold(0.0, f64::max);
        assert!(tallest > 8.0, "tallest {tallest}");
    }

    #[test]
    fn taller_variants_take_the_canopy() {
        for (light, wet) in [(100.0, 0.9), (60.0, 0.5), (40.0, 0.3)] {
            let mut short = PlantGenome::grass();
            short.max_height = 0.3;
            short.wood_share = 0.15;
            let mut tall = short.clone();
            tall.max_height = 0.6;
            let mut p = Plot::new(&[short, tall], climate(293.0, wet, light));
            p.run(150);
            let leaf = |l: u32| p.sum(|c, _| if c.lineage == l { c.leaf } else { 0.0 });
            // The taller variant holds the canopy; in bright light the short one
            // can persist beneath it as a shade-tolerant understory.
            assert!(
                leaf(1) > leaf(0),
                "light {light}: leaves short {} tall {}",
                leaf(0),
                leaf(1)
            );
        }
    }

    #[test]
    fn each_place_goes_to_plants_built_for_it() {
        let site = Site {
            shares: [0.6, 0.2, 0.1, 0.1],
            salt: [[0.5; 2], [0.5; 2], [5.0, 40.0], [0.5; 2]],
            depth: 2.0,
            soil: 1.5,
        };
        let grown = |kinds: &[PlantGenome]| -> Vec<[f64; 4]> {
            let mut p = Plot::on(site, kinds, climate(297.0, 0.8, 100.0));
            p.run(120);
            (0..kinds.len() as u32)
                .map(|k| Place::ALL.map(|place| p.of(k, place)))
                .collect()
        };
        let [ground, marsh, shore, shallows] = [0, 1, 2, 3];
        let (grass, tree) = (PlantGenome::grass(), PlantGenome::tree());
        let cool = grown(&[grass.clone(), tree.clone(), PlantGenome::reed()]);
        assert!(cool[1][ground] > 100.0 * cool[2][ground], "{cool:?}");
        for wet in [marsh, shore, shallows] {
            assert!(cool[2][wet] > 1e-3, "{cool:?}");
            for dry in [0, 1] {
                assert!(cool[dry][wet] < 0.01 * cool[2][wet], "{cool:?}");
            }
        }
        // Where it never freezes, trees with air channels take the shore.
        let warm = grown(&[grass, tree, PlantGenome::reed(), PlantGenome::mangrove()]);
        assert!(warm[1][ground] > warm[3][ground], "{warm:?}");
        assert!(warm[3][shore] > warm[2][shore], "{warm:?}");
    }

    #[test]
    fn deep_roots_reach_water_that_shallow_ones_miss() {
        // Topsoil dry, subsoil moist, as in the dry season after good rains.
        let mut months = climate(299.0, 0.6, 110.0);
        for m in &mut months[4..] {
            m.wet = [0.05, 0.6];
            m.ease = [0.1, 1.0];
        }
        let shallow = PlantGenome::grass();
        let deep = PlantGenome {
            root_depth: 2.5,
            ..shallow.clone()
        };
        let site = Site::plain(2.0);
        let share = |g: &PlantGenome| -> f64 {
            let habit = Habit::of(g, &site, Place::Ground, 0.3, false);
            months
                .iter()
                .map(|m| habit.supply(g, Place::Ground, m, 0.0).0.iter().sum::<f64>())
                .sum::<f64>()
                / 12.0
        };
        assert!(share(&deep) > 1.3 * share(&shallow));
    }

    #[test]
    fn savanna_trees_and_grass_part_the_water_by_depth() {
        // Five wet months fill the ground; then the topsoil dries out first.
        let mut months = climate(299.0, 0.0, 120.0);
        for (m, mo) in months.iter_mut().enumerate() {
            let wet = if m < 5 {
                [0.7, 0.7]
            } else {
                [0.05, 0.6 - 0.05 * (m - 5) as f64]
            };
            mo.wet = wet;
            mo.ease = wet.map(|w: f64| (2.0 * w).min(1.0));
            mo.humidity = if m < 5 { 0.7 } else { 0.4 };
            // About 800 mm a year, of which less than half gets past the topsoil.
            let rain = if m < 5 { 6.0e-5 } else { 1.0e-6 };
            mo.entered = [rain, 0.45 * rain, 0.1 * rain];
        }
        let grown = |tree: PlantGenome| {
            let mut p = Plot::on(
                Site::plain(2.0),
                &[PlantGenome::savanna_grass(), tree],
                months,
            );
            p.run(400);
            let leaves = |l: u32| p.sum(|c, _| if c.lineage == l { c.leaf * SLA } else { 0.0 });
            (leaves(0), leaves(1))
        };
        let shallow = PlantGenome {
            root_depth: 0.4,
            ..PlantGenome::acacia()
        };
        let (grass, trees) = grown(PlantGenome::acacia());
        assert!(grass > 1.0 && trees > 0.5, "grass {grass} trees {trees}");
        // Trees that look for water where the grass does crowd it.
        let (crowded, rivals) = grown(shallow);
        assert!(
            crowded < 0.9 * grass,
            "grass {grass}, or {crowded} beside {rivals} of trees"
        );
    }

    #[test]
    fn stored_water_carries_fleshy_plants_through_drought() {
        let of = |holds: f64, leaks: f64| Water {
            wanted: [2.0; 12],
            most: [10.0; 12],
            leaks: [leaks; 12],
            // Rain in two months of the year.
            from: std::array::from_fn(|m| [if m < 2 { 1.0 } else { 0.0 }, 0.0, 0.0]),
            open: [1.0; 12],
            holds,
        };
        let (leaf, cactus) = (of(0.15, 0.3).drink([1.0; 3]), of(8.0, 0.1).drink([1.0; 3]));
        assert!(leaf.dry > 8.0, "{}", leaf.dry);
        assert!(cactus.dry < 0.5, "{}", cactus.dry);
        assert!(cactus.used[3] > 0.5);
        // Water out equals water in.
        let taken: f64 = cactus.taken.iter().sum();
        assert!((taken - cactus.drew.iter().sum::<f64>()).abs() < 1e-9);
    }

    #[test]
    fn wood_costs_more_on_heavy_worlds() {
        let (tree, mut weed) = (PlantGenome::tree(), PlantGenome::tree());
        weed.land = 0.0;
        let of = |g: &PlantGenome, gravity: f64, ocean: bool| {
            wood_coefficient(g, gravity, Place::Ground, ocean)
        };
        assert!(of(&tree, 2.0, false) > of(&tree, 1.0, false));
        assert!(of(&weed, 1.0, true) < of(&weed, 1.0, false));
        let h = height_from_wood(WOOD_COEF * 10f64.powf(WOOD_EXPONENT), WOOD_COEF);
        assert!((h - 10.0).abs() < 1e-9);
    }
}
