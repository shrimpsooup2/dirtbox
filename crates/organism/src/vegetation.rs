//! Vegetation: producers as cohorts in every cell (design §7.1, §7.6), in the
//! spirit of forest gap models.
//!
//! A cohort is one lineage at one size in one cell: individuals per m², their
//! height, and carbon in leaves, wood, roots and storage. Each year, light
//! filters down through the canopy (I = I₀·e^(−k·LAI above)), and every
//! cohort photosynthesises with the light it gets, limited by temperature,
//! soil water, CO₂ and nutrients. It pays for its tissues' upkeep, grows,
//! gets taller only by building wood (which costs more the stronger the
//! gravity), thins as crowns crowd, sheds litter, dies, and makes seeds
//! that may land nearby or in the next cell. Nothing decides that trees
//! should exist: height pays only where neighbours shade you.
//!
//! **Time-lapse (decision 13).** Plants live for decades, so their demography
//! runs on a faster clock: each planet year stands for `time_lapse` plant
//! years, each one driven by the cell's monthly climate over the last planet
//! year. Litter rots on the same clock, so the carbon cycle stays balanced.

use rayon::prelude::*;

use dirtbox_chemistry::metabolism::{NIT, PHOS};
use dirtbox_chemistry::{
    AtmosphereChange, Biosphere, Environment, Habitat, Milestone, Module, moles_per_bar,
    uv_exposure,
};
use dirtbox_climate::physics::saturated_column_water;
use dirtbox_climate::transport::Geometry;
use dirtbox_climate::{CANOPY_BREATHES, Roots};
use dirtbox_core::Rng;
use dirtbox_core::lineage::{Lineage, LineageId, Lineages};
use dirtbox_grid::CellId;
use dirtbox_planet::Terrain;
use dirtbox_planet::stars::{BANDS, Spectrum};

use crate::dead::Dead;
use crate::growth::{
    CellOut, Draught, LEAF_CN, MONTH_SECONDS, Month, P_PER_N, ROOT_CN, SLA, SNOW_DENSITY, Seeds,
    WOOD_CN, YearContext, crown_area, flesh_per_leaf, grow_cell, height_from_wood, sow,
    wood_coefficient,
};
use crate::places::{PLACES, Place, Site, resettle};
use crate::plant::{FORMS, GrowthForm, PlantGenome};
use crate::water::{self, Air};

/// Cohorts per place in a cell: as many in open ground, and fewer in the
/// smaller places.
pub const COHORTS: usize = 10;
const COHORTS_ELSEWHERE: usize = 6;
/// Leaves per m² of ground below which a cell counts as bare.
pub const BARE: f64 = 0.01;

const GRADUATION_DOMAIN: u64 = 0x6AD0;

/// Plant years a new lineage is protected from merging.
const SHIELD_YEARS: f64 = 40.0;
/// How far a well-dispersed seed can carry in a plant year, on the wind or on
/// animals, and afloat, m.
const SEED_RANGE: f64 = 30_000.0;
const DRIFT_RANGE: f64 = 300_000.0;
/// Seeds that stay in the kind of place where they ripened, of those that
/// don't leave the cell.
const NEAR_PARENT: f64 = 0.5;
/// Microbial biomass N and P per C (Redfield), for graduating colonies.
const MICROBE_N: f64 = 16.0 / 106.0;
const MICROBE_P: f64 = 1.0 / 106.0;

#[derive(Clone, Debug, PartialEq)]
pub struct VegetationParams {
    /// Plant years per planet year (decision 13).
    pub time_lapse: f64,
    /// Chance per reproducing cohort per plant year that some of its seeds
    /// carry a mutation, before the player's multiplier.
    pub mutation_rate: f64,
    /// Chance per colony-forming strain population per geologic year of
    /// becoming a multicellular producer, before the structural multiplier.
    pub graduation_rate: f64,
}

impl Default for VegetationParams {
    fn default() -> Self {
        Self {
            time_lapse: 20.0,
            mutation_rate: 0.05,
            graduation_rate: 0.02,
        }
    }
}

/// One lineage at one size in one place of a cell.
#[derive(Clone, Debug, PartialEq)]
pub struct Cohort {
    pub lineage: LineageId,
    /// Where in the cell it stands.
    pub place: Place,
    /// Individuals per m² of cell.
    pub density: f64,
    /// Height, m.
    pub height: f64,
    /// Carbon in each tissue, mol C per m² of cell.
    pub leaf: f64,
    /// Tissue that leaves need besides: flesh that holds water, and what makes
    /// evergreen leaves last.
    pub flesh: f64,
    pub wood: f64,
    pub root: f64,
    pub store: f64,
    /// Plant years since the cohort formed.
    pub age: f64,
    /// Plant years a new lineage is kept from being merged into another, so
    /// that selection, not bookkeeping, decides its fate.
    pub shielded: f64,
    /// How much more ground each crown covers than among its equals: plants
    /// spread into the gaps around them.
    pub spread: f64,
    /// Share of its leaves that are green in each month of the planet's year.
    /// The others are withered: standing hay, or fallen beneath their tree.
    pub green: [f32; 12],
}

/// What a cohort offers those who eat leaves.
#[derive(Clone, Copy, Debug)]
pub struct Forage {
    /// Its place in the cell's list, and its lineage.
    pub cohort: usize,
    pub lineage: LineageId,
    /// Green leaves within reach, withered ones, which all lie low, and all
    /// leaves that it has, mol C per m² of cell.
    pub leaves: f64,
    pub withered: f64,
    pub all: f64,
}

impl Cohort {
    /// A young cohort holding `carbon` mol C m⁻² in tissues, at the size that
    /// its seed gives it on an Earth-like world.
    pub(crate) fn seedlings(
        lineage: LineageId,
        g: &PlantGenome,
        place: Place,
        carbon: f64,
    ) -> Self {
        let fleshy = flesh_per_leaf(g);
        let leaf = 0.5 * carbon / (1.0 + fleshy);
        let wood = 0.15 * carbon;
        let per = (g.seed_mass as f64 * 0.15).max(1e-12);
        let coef = wood_coefficient(g, 1.0, place, false);
        Self {
            lineage,
            place,
            density: wood / per,
            height: height_from_wood(per, coef).clamp(0.002, (g.max_height as f64).max(0.002)),
            leaf,
            flesh: leaf * fleshy,
            wood,
            root: 0.35 * carbon,
            store: 0.0,
            age: 0.0,
            shielded: 0.0,
            spread: 1.0,
            green: [1.0; 12],
        }
    }

    /// Its green leaves in some month of the planet's year, mol C m⁻².
    pub fn green(&self, month: usize) -> f64 {
        self.leaf * self.green[month % 12] as f64
    }

    /// Ground that their crowns cover between them, m² per m² of cell.
    pub(crate) fn crowns(&self) -> f64 {
        self.density * crown_area(self.height) * self.spread
    }

    pub fn biomass(&self) -> f64 {
        self.tissue() + self.store
    }

    /// Everything but the sugar in store, mol C m⁻².
    pub(crate) fn tissue(&self) -> f64 {
        self.leaf + self.flesh + self.wood + self.root
    }

    pub fn nitrogen(&self) -> f64 {
        self.leaf / LEAF_CN + self.root / ROOT_CN + (self.wood + self.flesh) / WOOD_CN
    }

    pub(crate) fn scale(&mut self, f: f64) {
        self.density *= f;
        self.leaf *= f;
        self.flesh *= f;
        self.wood *= f;
        self.root *= f;
        self.store *= f;
    }

    /// The share `f` of the cohort's plants.
    pub(crate) fn part(&self, f: f64) -> Self {
        let mut part = self.clone();
        part.scale(f);
        part
    }
}

#[derive(Clone, Debug, Default)]
pub struct VegetationStats {
    /// Living plant carbon, mol C.
    pub biomass: f64,
    pub land_biomass: f64,
    pub water_biomass: f64,
    /// Biomass by growth form (see [`GrowthForm::ALL`]), mol C.
    pub form_biomass: [f64; FORMS],
    /// Biomass on land by place (see [`Place::ALL`]), mol C.
    pub place_biomass: [f64; PLACES],
    /// Gross and net production in the last plant year, mol C per plant year.
    pub gpp: f64,
    pub npp: f64,
    /// Litter, mol C.
    pub litter: f64,
    /// Peat, mol C, and the land it lies under, m².
    pub peat: f64,
    pub peatland: f64,
    pub cohorts: usize,
    pub lineages: usize,
    /// Share of land cells with a leaf area index above 0.5.
    pub green_land: f64,
    /// Share of land cells under a canopy ≥ 10 m with LAI ≥ 2.
    pub forest_land: f64,
    /// Tallest cohort anywhere, m.
    pub tallest: f64,
    /// Plant years simulated.
    pub plant_years: u64,
}

pub struct Vegetation {
    pub params: VegetationParams,
    seed: u64,
    cells: Vec<Vec<Cohort>>,
    /// Month of the planet's year, 0–11.
    month: usize,
    /// Litter and peat.
    dead: Vec<Dead>,
    registry: Lineages<PlantGenome>,
    clim: Vec<[Month; 12]>,
    /// The places in each cell.
    sites: Vec<Site>,
    /// Leaf area index per cell (m² leaf per m² of cell), for the climate.
    lai: Vec<f64>,
    /// How each cell's plants draw water, through the year.
    draughts: Vec<Draught>,
    /// Plant years owed to the clock.
    owed: f64,
    /// Geologic years since the last graduation check.
    since_check: f64,
    years: u64,
    /// Phosphorus that roots have freed from rock so far, mol.
    from_rock: f64,
    pending: AtmosphereChange,
    stats: VegetationStats,
    /// The colour of the light at the ground (updated daily), and the harsh
    /// ultraviolet the stars send relative to Earth's.
    bands: [f64; BANDS],
    uv_relative: f64,
}

impl Vegetation {
    pub fn new(cell_count: usize, params: VegetationParams, seed: u64) -> Self {
        Self {
            params,
            seed,
            cells: vec![Vec::new(); cell_count],
            month: 0,
            dead: vec![Dead::default(); cell_count],
            registry: Lineages::default(),
            clim: vec![[Month::default(); 12]; cell_count],
            sites: vec![Site::default(); cell_count],
            lai: vec![0.0; cell_count],
            draughts: vec![Draught::default(); cell_count],
            owed: 0.0,
            since_check: 0.0,
            years: 0,
            from_rock: 0.0,
            pending: AtmosphereChange::default(),
            stats: VegetationStats::default(),
            bands: Spectrum::sunlight().surface,
            uv_relative: 1.0,
        }
    }

    pub fn registry(&self) -> &Lineages<PlantGenome> {
        &self.registry
    }

    pub fn lineage(&self, id: LineageId) -> Option<&Lineage<PlantGenome>> {
        self.registry.get(id)
    }

    pub fn stats(&self) -> &VegetationStats {
        &self.stats
    }

    pub fn cohorts(&self, cell: CellId) -> &[Cohort] {
        &self.cells[cell as usize]
    }

    /// Leaf area index of each cell (m² of leaves per m² of ground).
    pub fn leaf_area(&self) -> &[f64] {
        &self.lai
    }

    /// The places that a cell offered its plants in the last plant year.
    pub fn site(&self, cell: CellId) -> &Site {
        &self.sites[cell as usize]
    }

    /// Hands the climate each cell's leaves, and how they draw water at this
    /// time of the planet's year (`phase`, 0–1).
    pub fn dress(&self, phase: f64, canopy: &mut [f64], roots: &mut [Roots]) {
        canopy.copy_from_slice(&self.lai);
        let month = (phase.rem_euclid(1.0) * 12.0) as usize % 12;
        for (i, roots) in roots.iter_mut().enumerate() {
            let draught = &self.draughts[i];
            let year: f64 = draught.asked.iter().sum();
            if year <= 0.0 {
                *roots = Roots::default();
                continue;
            }
            let [top, sub, tap] = draught.roots.map(|x| x / year);
            let cover = 1.0 - (-0.5 * self.lai[i]).exp();
            let ground = self.sites[i].shares[Place::Ground.index()];
            let most = self.clim[i][month].thirst.max(0.0)
                * MONTH_SECONDS
                * CANOPY_BREATHES
                * cover
                * ground;
            let open = if most > 0.0 {
                (draught.asked[month] / most).min(1.0)
            } else {
                0.0
            };
            *roots = Roots {
                top,
                sub,
                tap,
                open,
            };
        }
    }

    /// Litter in a cell: (mol C m⁻², mol N m⁻²).
    pub fn litter(&self, cell: CellId) -> (f64, f64) {
        let d = &self.dead[cell as usize];
        (d.litter + d.bog, d.litter_n + d.bog_n)
    }

    /// Everything dead in a cell, peat included.
    pub fn dead(&self, cell: CellId) -> &Dead {
        &self.dead[cell as usize]
    }

    /// Living plant carbon in a cell, mol C m⁻².
    pub fn biomass(&self, cell: CellId) -> f64 {
        self.cells[cell as usize].iter().map(Cohort::biomass).sum()
    }

    /// Height of a cell's canopy, m: how tall the plants stand that carry the
    /// highest tenth of its leaves (0 where there are hardly any).
    pub fn canopy_height(&self, cell: CellId) -> f64 {
        let mut plants: Vec<&Cohort> = self.cells[cell as usize].iter().collect();
        plants.sort_by(|a, b| b.height.total_cmp(&a.height));
        let leaves: f64 = plants.iter().map(|c| c.leaf).sum();
        if leaves * SLA < BARE {
            return 0.0;
        }
        let mut above = 0.0;
        plants
            .iter()
            .find(|c| {
                above += c.leaf;
                above >= 0.1 * leaves
            })
            .map_or(0.0, |c| c.height)
    }

    /// The cohort with the most biomass in a cell.
    pub fn dominant(&self, cell: CellId) -> Option<&Cohort> {
        self.cells[cell as usize]
            .iter()
            .max_by(|a, b| a.biomass().total_cmp(&b.biomass()))
    }

    pub fn is_alive(&self) -> bool {
        self.cells.iter().any(|c| !c.is_empty())
    }

    /// Leaf carbon an eater reaching `reach` m above the ground can get at in
    /// a cell at this time of year, mol C m⁻², not counting withered ones.
    /// Leaves are spread over a plant's height, so a short eater reaches all of
    /// a herb but only the lowest part of a tree.
    pub fn reachable_leaves(&self, cell: CellId, reach: f64) -> f64 {
        Place::ALL
            .iter()
            .map(|&place| self.leaves_at(cell, place, reach))
            .sum()
    }

    /// Leaves on the plants of a cell that an eater reaching `reach` m above the
    /// ground can get at, mol C m⁻²: green ones and withered ones.
    pub fn fodder(&self, cell: CellId, reach: f64) -> [f64; 2] {
        let all = Place::ALL.iter();
        let all = all.flat_map(|&place| self.forage(cell, place, reach));
        all.fold([0.0; 2], |s, f| [s[0] + f.leaves, s[1] + f.withered])
    }

    /// The same of the plants in one place of the cell only.
    pub fn leaves_at(&self, cell: CellId, place: Place, reach: f64) -> f64 {
        self.forage(cell, place, reach).map(|f| f.leaves).sum()
    }

    /// What each cohort in one place of a cell offers an eater that reaches
    /// `reach` m above the ground.
    pub fn forage(
        &self,
        cell: CellId,
        place: Place,
        reach: f64,
    ) -> impl Iterator<Item = Forage> + '_ {
        let cohorts = self.cells[cell as usize].iter().enumerate();
        cohorts
            .filter(move |(_, c)| c.place == place)
            .map(move |(cohort, c)| Forage {
                cohort,
                lineage: c.lineage,
                leaves: c.green(self.month) * (reach / c.height.max(1e-6)).min(1.0),
                withered: c.leaf - c.green(self.month),
                all: c.leaf,
            })
    }

    /// Leaf area in one place of a cell, m² per m² of that place: all of it, and
    /// what is green and within `reach` m of the ground.
    pub fn leaf_area_at(&self, cell: CellId, place: Place, reach: f64) -> [f64; 2] {
        let share = self.sites[cell as usize].shares[place.index()];
        let (mut all, mut low) = (0.0, 0.0);
        let here = self.cells[cell as usize].iter();
        for c in here.filter(|c| c.place == place) {
            all += c.leaf;
            low += c.green(self.month) * (reach / c.height.max(1e-6)).min(1.0);
        }
        // Guard: a place too small to be on the map holds nothing.
        let per = if share > 1e-6 { SLA / share } else { 0.0 };
        [all * per, low * per]
    }

    /// Eats up to `amount` mol C per m² of cell of one cohort's green leaves
    /// within `reach`, or of its `withered` ones. Returns what was taken: (mol C
    /// m⁻², mol N m⁻², kg of the leaves' own water m⁻²). Withered leaves have
    /// none, and hold the full nitrogen of leaves, of which their plant would
    /// have drawn the share [`RESORPTION`] back. The plants keep their stems and
    /// roots and regrow leaves from their stores.
    pub fn graze(
        &mut self,
        cell: CellId,
        cohort: usize,
        reach: f64,
        withered: bool,
        amount: f64,
    ) -> (f64, f64, f64) {
        let c = &mut self.cells[cell as usize][cohort];
        let green = c.green(self.month);
        let offered = if withered {
            c.leaf - green
        } else {
            green * (reach / c.height.max(1e-6)).min(1.0)
        };
        // Guard: never more than is there.
        let taken = amount.clamp(0.0, offered.max(0.0));
        c.leaf -= taken;
        let juice = if withered {
            0.0
        } else {
            taken * SLA * water::held(self.registry.genome(c.lineage))
        };
        (taken, taken / LEAF_CN, juice)
    }

    /// Takes up to `amount` mol C per m² of cell of the litter in one place of
    /// it, with its share of the litter's nitrogen. Returns (mol C m⁻², mol N
    /// m⁻²).
    pub fn take_litter(&mut self, cell: CellId, place: Place, amount: f64) -> (f64, f64) {
        self.dead[cell as usize].take(place, amount)
    }

    /// Adds dead matter (dung, carcasses) to the litter in one place of a cell,
    /// mol per m² of cell.
    pub fn add_litter(&mut self, cell: CellId, place: Place, carbon: f64, nitrogen: f64) {
        self.dead[cell as usize].fall_in(place, carbon, nitrogen);
    }

    /// Carbon in plants, litter and peat, mol C (conserved with the air's CO₂).
    pub fn carbon_inventory(&self, geo: &Geometry) -> f64 {
        (0..self.cells.len())
            .map(|i| {
                (self.cells[i].iter().map(Cohort::biomass).sum::<f64>() + self.dead[i].carbon())
                    * geo.area[i]
            })
            .sum()
    }

    /// Phosphorus that roots have freed from rock since the start, mol.
    pub fn phosphorus_from_rock(&self) -> f64 {
        self.from_rock
    }

    /// Nitrogen in plants, litter and peat, mol N. They hold phosphorus in
    /// proportion ([`P_PER_N`]).
    pub fn nitrogen_inventory(&self, geo: &Geometry) -> f64 {
        (0..self.cells.len())
            .map(|i| {
                (self.cells[i].iter().map(Cohort::nitrogen).sum::<f64>() + self.dead[i].nitrogen())
                    * geo.area[i]
            })
            .sum()
    }

    /// Atmospheric change not yet handed back (from seeding).
    pub fn take_pending(&mut self) -> AtmosphereChange {
        std::mem::take(&mut self.pending)
    }

    pub fn hash_words(&self, write: &mut dyn FnMut(u64)) {
        write(self.years);
        write(self.owed.to_bits());
        for (i, cell) in self.cells.iter().enumerate() {
            let d = &self.dead[i];
            for v in [
                d.litter,
                d.litter_n,
                d.bog,
                d.bog_n,
                d.drowned,
                d.drowned_n,
                d.peat,
                d.peat_n,
                d.marsh,
                d.peatland,
            ] {
                write(v.to_bits());
            }
            for c in cell {
                write(c.lineage as u64);
                write(c.place.index() as u64);
                for v in [
                    c.density, c.height, c.leaf, c.flesh, c.wood, c.root, c.store, c.age,
                    c.shielded, c.spread,
                ] {
                    write(v.to_bits());
                }
                for v in c.green {
                    write(v.to_bits() as u64);
                }
            }
        }
        write(self.registry.total_ever());
    }

    /// Plants one lineage of a genome in each of `cells` (the player's
    /// seeding tool, and tests), all over each cell, drawing its `biomass`
    /// (mol C m⁻²) from the air.
    pub fn introduce(
        &mut self,
        env: &Environment,
        cells: &[CellId],
        genome: PlantGenome,
        biomass: f64,
    ) -> LineageId {
        let geo = env.climate.geometry();
        let id = self.registry.insert(genome, None, env.start);
        for &cell in cells {
            let c = cell as usize;
            if self.sites[c].shares == [0.0; PLACES] {
                self.sites[c] = self.survey(env, c);
            }
            let g = self.registry.genome(id);
            for (place, share) in Place::ALL.into_iter().zip(self.sites[c].landing()) {
                if share <= 0.0 {
                    continue;
                }
                let cohort = Cohort::seedlings(id, g, place, share * biomass);
                self.pending.co2 -= cohort.biomass() * geo.area[c];
                self.pending.n2 -= 0.5 * cohort.nitrogen() * geo.area[c];
                self.cells[c].push(cohort);
            }
            self.merge_cohorts(c);
        }
        id
    }

    /// Looks over the places of cell `i`, by the water it had over the last
    /// year, or has now if nothing is known yet.
    fn survey(&self, env: &Environment, i: usize) -> Site {
        let c = env.climate;
        let months = &self.clim[i];
        let (marsh, lake) = if months.iter().any(|m| m.seen) {
            let mean = |of: fn(&Month) -> f64| months.iter().map(of).sum::<f64>() / 12.0;
            (mean(|m| m.marsh), mean(|m| m.lake))
        } else {
            (c.land.wetland[i], c.land.lake_share[i])
        };
        let sea = env
            .grid
            .neighbours(i as CellId)
            .iter()
            .filter(|&&j| env.terrain.is_ocean(j))
            .map(|&j| c.salt.sea_surface(j as usize) * 1e3)
            .fold(0.0, f64::max);
        Site::survey(env, i, marsh, lake, sea)
    }

    /// Records today's climate into the monthly climatology, then runs any
    /// plant years owed. Returns the change to the atmosphere.
    pub fn step(
        &mut self,
        env: &Environment,
        life: &mut Biosphere,
        dt: f64,
        geologic_years: f64,
        mutation_multiplier: f64,
        structural_multiplier: f64,
    ) -> AtmosphereChange {
        let n = self.cells.len();
        assert_eq!(n, env.grid.cell_count(), "vegetation and grid disagree");
        self.observe(env, life, dt);
        let spectrum = env.planet.spectrum(env.start + dt / 2.0);
        self.bands = spectrum.surface;
        self.uv_relative = spectrum.uv_relative;
        self.since_check += geologic_years;
        self.owed += dt / env.planet.year_seconds() * self.params.time_lapse;
        if self.owed >= 1.0 {
            let years = std::mem::take(&mut self.since_check);
            self.graduate(env, life, years, structural_multiplier);
        }
        while self.owed >= 1.0 {
            self.owed -= 1.0;
            self.plant_year(env, life, mutation_multiplier);
        }
        std::mem::take(&mut self.pending)
    }

    fn observe(&mut self, env: &Environment, life: &Biosphere, dt: f64) {
        let light = life.light();
        if light.len() != self.clim.len() {
            return;
        }
        let year = env.planet.year_seconds();
        let month = (((env.start + dt / 2.0) / year).rem_euclid(1.0) * 12.0) as usize % 12;
        self.month = month;
        let blend = (dt / (year / 12.0)).min(1.0);
        let c = env.climate;
        let gravity = env.planet.body.gravity();
        for (i, months) in self.clim.iter_mut().enumerate() {
            let cell = i as CellId;
            let ocean = env.terrain.is_ocean(cell);
            let humidity = (c.vapour[i]
                / saturated_column_water(c.temperature[i], gravity).max(1e-9))
            .min(1.0);
            let mut now = Month {
                temp: c.temperature[i],
                light: light[i],
                humidity,
                seen: true,
                ..Month::default()
            };
            if ocean {
                now.temp = now.temp.max(271.4);
            } else {
                let land = &c.land;
                now.thirst = c.thirst[i];
                now.wet = [land.surface_wetness(i), land.subsoil_wetness(i)];
                now.ease = land.ease(i);
                now.thawed = land.thawed_layers(i)[0];
                now.table = land.water_table[i];
                now.entered = land.entered(i);
                now.drawn = land.drawn(i);
                now.dried = land.dried(i);
                now.snow = c.snow(i) / SNOW_DENSITY;
                now.marsh = life.shape(cell).marsh;
                now.lake = life.shape(cell).lake;
            }
            if months[month].seen {
                months[month].follow(&now, blend);
            } else {
                months[month] = now;
            }
            // Months that haven't come yet: assume the average of what has.
            if months.iter().any(|m| !m.seen) {
                let seen: Vec<Month> = months.iter().filter(|m| m.seen).copied().collect();
                let mut average = seen[0];
                for (k, m) in seen.iter().enumerate().skip(1) {
                    average.follow(m, 1.0 / (k + 1) as f64);
                }
                average.seen = false;
                months
                    .iter_mut()
                    .filter(|m| !m.seen)
                    .for_each(|m| *m = average);
            }
        }
    }

    /// Colonies of sticky, specialised photosynthetic cells may become
    /// multicellular producers (design §6.2).
    fn graduate(
        &mut self,
        env: &Environment,
        life: &mut Biosphere,
        geologic_years: f64,
        multiplier: f64,
    ) {
        let p = self.params.graduation_rate * geologic_years * multiplier;
        if p <= 0.0 {
            return;
        }
        let now = env.start;
        let mut first = None;
        for cell in env.grid.cells() {
            let candidates: Vec<(u32, f64)> = life
                .strains_in(cell)
                .into_iter()
                .filter(|&(id, b)| {
                    let g = &life.strain(id).unwrap().genome;
                    b >= 0.005
                        && g.adhesion >= 0.4
                        && g.differentiation >= 0.4
                        && g.efficiency(Module::OxygenicPhotosynthesis) >= 0.2
                })
                .collect();
            if candidates.is_empty() {
                continue;
            }
            let mut rng = Rng::stream(self.seed, GRADUATION_DOMAIN, cell as u64, self.years);
            for (id, b) in candidates {
                if !rng.chance(1.0 - (-p).exp()) || self.cells[cell as usize].len() >= COHORTS {
                    continue;
                }
                let ocean = env.terrain.is_ocean(cell);
                let genome = PlantGenome::from_strain(&life.strain(id).unwrap().genome, !ocean);
                let taken = life.take_biomass(cell, Habitat::Ground, id, 0.5 * b);
                let lineage = self.registry.insert(genome, None, now);
                let g = self.registry.genome(lineage);
                let cohort = Cohort::seedlings(lineage, g, Place::Ground, taken);
                // The colony's surplus nutrients go back to the water.
                let pools = &mut life.pools_mut()[cell as usize];
                let n_excess = taken * MICROBE_N - cohort.nitrogen();
                pools[NIT] += n_excess;
                pools[PHOS] += taken * MICROBE_P - cohort.nitrogen() * P_PER_N;
                self.cells[cell as usize].push(cohort);
                first.get_or_insert(cell);
            }
        }
        if first.is_some() {
            life.record_milestone(Milestone::Multicellular, now);
        }
    }

    /// One plant year everywhere.
    fn plant_year(&mut self, env: &Environment, life: &mut Biosphere, mutation_multiplier: f64) {
        let geo = env.climate.geometry();
        let planet = env.planet;
        let atm = &planet.atmosphere;
        let mpb = moles_per_bar(planet);
        let ocean = env.terrain.ocean_mask();
        let air_oxygen = atm.o2 / 0.21;
        let crossing = |range: f64| -> Vec<f64> {
            geo.area
                .iter()
                .map(|a| (range / a.sqrt()).min(1.0))
                .collect()
        };
        let (blown, drifting) = (crossing(SEED_RANGE), crossing(DRIFT_RANGE));
        let minerals: Vec<f64> = (0..ocean.len())
            .map(|i| env.terrain.fresh_rock(i))
            .collect();

        // Waters rise and fall, and the plants find themselves elsewhere.
        let sites: Vec<Site> = (0..self.cells.len())
            .into_par_iter()
            .map(|i| self.survey(env, i))
            .collect();
        self.cells
            .par_iter_mut()
            .zip(self.dead.par_iter_mut())
            .zip(self.sites.par_iter_mut())
            .zip(sites)
            .for_each(|(((cohorts, dead), site), now)| {
                if now.differs(site) {
                    if site.shares != [0.0; PLACES] {
                        resettle(cohorts, dead, site, &now);
                    }
                    *site = now;
                } else {
                    // Too little moved to matter.
                    site.salt = now.salt;
                    site.depth = now.depth;
                    site.soil = now.soil;
                }
            });

        let pressure = atm.pressure_bar().max(1e-9);
        let ctx = YearContext {
            registry: &self.registry,
            clim: &self.clim,
            sites: &self.sites,
            ocean,
            minerals: &minerals,
            crossing: &blown,
            drifting: &drifting,
            air: Air {
                co2: atm.co2 / pressure,
                o2: atm.o2 / pressure,
                pressure: atm.pressure(),
            },
            co2_left: (0.5 * atm.co2 * mpb / self.stats.gpp.max(1e-300)).min(1.0),
            // Without an ozone layer, UV scorches anything on land.
            uv: uv_exposure(air_oxygen) * self.uv_relative,
            gravity: planet.relative_gravity(),
            mutation: self.params.mutation_rate * mutation_multiplier,
            lapse: self.params.time_lapse,
            seed: self.seed,
            tick: self.years,
            bands: self.bands,
        };
        let [soil, marsh, lake] = life.rooted_mut();
        let outs: Vec<CellOut> = self
            .cells
            .par_iter_mut()
            .zip(self.dead.par_iter_mut())
            .zip(soil.par_iter_mut())
            .zip(marsh.par_iter_mut())
            .zip(lake.par_iter_mut())
            .enumerate()
            .map(|(i, ((((cohorts, dead), soil), marsh), lake))| {
                grow_cell(&ctx, i, cohorts, dead, [soil, marsh, lake])
            })
            .collect();

        // Seeds: some stay near their parents, some fall anywhere in the cell,
        // and some leave it.
        let mut incoming: Vec<Vec<Seeds>> = vec![Vec::new(); self.cells.len()];
        let coasts = Coastline {
            env,
            sites: &self.sites,
        };
        let scatter = |to: &mut Vec<Seeds>, seeds: Seeds, over: [f64; PLACES]| {
            for (place, share) in Place::ALL.into_iter().zip(over) {
                if share > 0.0 && seeds.carbon > 0.0 {
                    to.push(Seeds {
                        place,
                        ..seeds.part(share)
                    });
                }
            }
        };
        let mut change = AtmosphereChange::default();
        let (mut gpp, mut npp) = (0.0, 0.0);
        let mut mutants = Vec::new();
        for (i, out) in outs.into_iter().enumerate() {
            let a = geo.area[i];
            change.co2 += out.co2 * a;
            change.n2 -= 0.5 * out.n_fixed * a;
            self.from_rock += out.from_rock * a;
            gpp += out.gpp * a;
            npp += out.npp * a;
            self.draughts[i] = out.draught;
            for seeds in out.seeds_local {
                incoming[i].push(seeds.part(NEAR_PARENT));
                scatter(
                    &mut incoming[i],
                    seeds.part(1.0 - NEAR_PARENT),
                    self.sites[i].landing(),
                );
            }
            let neighbours = env.grid.neighbours(i as CellId);
            let share = 1.0 / neighbours.len() as f64;
            for seeds in out.seeds_out {
                for &j in neighbours {
                    let r = share * a / geo.area[j as usize];
                    let over = self.sites[j as usize].landing();
                    scatter(&mut incoming[j as usize], seeds.part(r), over);
                }
            }
            for seeds in out.seeds_afloat {
                if seeds.carbon <= 0.0 {
                    continue;
                }
                let shores = coasts.downstream(i, seeds.place);
                let share = 1.0 / shores.len() as f64;
                for j in shores {
                    let r = share * a / geo.area[j];
                    scatter(&mut incoming[j], seeds.part(r), self.sites[j].stranding());
                }
            }
            mutants.extend(out.mutants.into_iter().map(|m| (i, m)));
        }

        // Sowing: seeds that find light and room become seedlings.
        self.cells
            .par_iter_mut()
            .zip(self.dead.par_iter_mut())
            .zip(incoming.into_par_iter())
            .enumerate()
            .for_each(|(i, ((cohorts, dead), seeds))| {
                let grown = cohorts.len();
                sow(&ctx, i, cohorts, dead, seeds);
                debug_assert!(cohorts.len() >= grown);
            });
        // New mutations get their lineages.
        let now = env.start;
        for (i, (ci, genome)) in mutants {
            let parent = &mut self.cells[i][ci];
            let serial = self.registry.get(parent.lineage).map(|r| r.serial);
            let mut child = parent.part(0.1);
            parent.scale(0.9);
            child.lineage = self.registry.insert(genome, serial, now);
            child.shielded = SHIELD_YEARS;
            self.cells[i].push(child);
        }
        for c in 0..self.cells.len() {
            self.merge_cohorts(c);
        }

        self.years += 1;
        self.census(env.climate.geometry(), env.terrain, gpp, npp);
        let t = env.start;
        if self.stats.land_biomass >= 1e12 {
            life.record_milestone(Milestone::PlantsOnLand, t);
        }
        if self.stats.forest_land >= 0.01 {
            life.record_milestone(Milestone::Forests, t);
        }
        self.pending.add(&change);
    }

    /// Keeps at most [`COHORTS`] in a cell's open ground, and fewer in each of
    /// its other places.
    fn merge_cohorts(&mut self, c: usize) {
        let mut rest = std::mem::take(&mut self.cells[c]);
        for place in Place::ALL {
            let (mut here, others): (Vec<_>, Vec<_>) =
                rest.into_iter().partition(|x| x.place == place);
            rest = others;
            let room = if place == Place::Ground {
                COHORTS
            } else {
                COHORTS_ELSEWHERE
            };
            merge(&self.registry, &mut here, room);
            self.cells[c].append(&mut here);
        }
    }

    /// Recounts the statistics (and each cell's leaf area) from the current
    /// cohorts, keeping the last plant year's productivity. Call after
    /// planting so the totals don't wait for the next plant year.
    pub fn refresh_stats(&mut self, geo: &Geometry, terrain: &Terrain) {
        let (gpp, npp) = (self.stats.gpp, self.stats.npp);
        self.census(geo, terrain, gpp, npp);
    }

    fn census(&mut self, geo: &Geometry, terrain: &Terrain, gpp: f64, npp: f64) {
        let mut totals = vec![(0.0, 0u32); self.registry.capacity()];
        let mut s = VegetationStats {
            gpp,
            npp,
            plant_years: self.years,
            ..Default::default()
        };
        let mut land_cells = 0usize;
        let (mut green, mut forest) = (0usize, 0usize);
        for (i, cohorts) in self.cells.iter().enumerate() {
            let a = geo.area[i];
            let ocean = terrain.is_ocean(i as CellId);
            let mut lai = 0.0;
            let mut top: f64 = 0.0;
            for c in cohorts {
                let m = c.biomass() * a;
                totals[c.lineage as usize].0 += m;
                totals[c.lineage as usize].1 += 1;
                s.biomass += m;
                if ocean {
                    s.water_biomass += m;
                } else {
                    s.land_biomass += m;
                    s.place_biomass[c.place.index()] += m;
                }
                let form = self.registry.genome(c.lineage).form();
                let k = GrowthForm::ALL.iter().position(|&f| f == form).unwrap();
                s.form_biomass[k] += m;
                lai += c.leaf * SLA;
                if c.leaf > 1e-6 {
                    top = top.max(c.height);
                }
            }
            s.cohorts += cohorts.len();
            let d = &self.dead[i];
            s.litter += (d.litter + d.bog) * a;
            s.peat += d.peat * a;
            s.peatland += d.peatland * a;
            s.tallest = s.tallest.max(top);
            self.lai[i] = if ocean { 0.0 } else { lai };
            if !ocean {
                land_cells += 1;
                if lai > 0.5 {
                    green += 1;
                }
                if lai >= 2.0 && top >= 10.0 {
                    forest += 1;
                }
            }
        }
        self.registry.census(&totals);
        s.lineages = self.registry.len();
        s.green_land = green as f64 / land_cells.max(1) as f64;
        s.forest_land = forest as f64 / land_cells.max(1) as f64;
        self.stats = s;
    }

    /// After terraforming: producers in cells that switched between land and
    /// sea keep growing, but find the habitat they're adapted to (or not).
    pub fn terrain_changed(&mut self) {}
}

/// Keeps at most `room` cohorts, changing as little as possible: same-lineage
/// cohorts of similar height merge, then those whose merging makes the least
/// difference to what grows here.
fn merge(registry: &Lineages<PlantGenome>, cohorts: &mut Vec<Cohort>, room: usize) {
    cohorts.retain(|x| x.density > 1e-12 && x.biomass() > 1e-12);
    let similar =
        |a: &Cohort, b: &Cohort| a.lineage == b.lineage && (a.height / b.height).ln().abs() < 0.2;
    let mut i = 0;
    while i < cohorts.len() {
        if let Some(j) = (i + 1..cohorts.len()).find(|&j| similar(&cohorts[i], &cohorts[j])) {
            let b = cohorts.remove(j);
            absorb(&mut cohorts[i], b);
        } else {
            i += 1;
        }
    }
    // Too many: some merge, the smaller into the larger. New mutants get a
    // third of the room for their first years, to show what they can do.
    while cohorts.len() > room {
        let mut trials: Vec<usize> = (0..cohorts.len())
            .filter(|&a| cohorts[a].shielded > 0.0)
            .collect();
        trials.sort_by(|&a, &b| cohorts[a].shielded.total_cmp(&cohorts[b].shielded));
        trials.truncate(room / 3);
        let all: f64 = cohorts.iter().map(|c| c.biomass()).sum();
        let mut best = (0, 1, f64::MAX);
        for a in 0..cohorts.len() {
            for b in a + 1..cohorts.len() {
                if trials.contains(&a) || trials.contains(&b) {
                    continue;
                }
                let differ = registry
                    .genome(cohorts[a].lineage)
                    .distance(registry.genome(cohorts[b].lineage))
                    + (cohorts[a].height / cohorts[b].height).ln().abs();
                // How much would turn into something how different; rare plants
                // unlike any other here still count for something.
                let turned = cohorts[a].biomass().min(cohorts[b].biomass()) / all;
                let d = differ * turned.powf(0.25);
                if d < best.2 {
                    best = (a, b, d);
                }
            }
        }
        let (a, b, _) = best;
        let (keep, gone) = if cohorts[a].biomass() >= cohorts[b].biomass() {
            (a, b)
        } else {
            (b, a)
        };
        let small = cohorts.remove(gone);
        let keep = if gone < keep { keep - 1 } else { keep };
        absorb(&mut cohorts[keep], small);
    }
    cohorts.sort_by(|a, b| {
        b.height
            .total_cmp(&a.height)
            .then(a.lineage.cmp(&b.lineage))
    });
}

/// Where water takes seeds.
struct Coastline<'a> {
    env: &'a Environment<'a>,
    sites: &'a [Site],
}

impl Coastline<'_> {
    /// Cells where seeds that fell into the water in a `place` of cell `i` may
    /// strand: downstream of marshes and lakes, and along the coast.
    fn downstream(&self, i: usize, place: Place) -> Vec<usize> {
        let terrain = self.env.terrain;
        let grid = self.env.grid;
        if place != Place::Shore && !terrain.is_ocean(i as CellId) {
            match self.env.climate.drainage().receiver[i] {
                Some(j) if !terrain.is_ocean(j) => return vec![j as usize],
                Some(_) => {}
                // A closed basin keeps them.
                None => return vec![i],
            }
        }
        let shore = |j: usize| self.sites[j].shares[Place::Shore.index()] > 0.0;
        let mut there: Vec<usize> = Vec::new();
        for &sea in grid.neighbours(i as CellId) {
            if terrain.is_ocean(sea) {
                there.extend(grid.neighbours(sea).iter().map(|&j| j as usize));
            }
        }
        there.extend(grid.neighbours(i as CellId).iter().map(|&j| j as usize));
        there.retain(|&j| j != i && !terrain.is_ocean(j as CellId) && shore(j));
        there.sort_unstable();
        there.dedup();
        if there.is_empty() {
            there.push(i);
        }
        there
    }
}

/// Adds cohort `b` into `a`, keeping `a`'s lineage. The plants of the one that
/// outweighs the other set the size of the rest, so that a carpet of seedlings
/// doesn't turn a forest into scrub: matter is kept, not head counts.
pub(crate) fn absorb(a: &mut Cohort, b: Cohort) {
    let model = if a.biomass() >= b.biomass() { &*a } else { &b };
    let (height, spread) = (model.height, model.spread);
    let (wood, count) = (model.wood, model.density);
    a.density = if wood > 0.0 {
        (a.wood + b.wood) / wood * count
    } else {
        a.density + b.density
    };
    (a.height, a.spread) = (height, spread);
    let leaves = a.leaf + b.leaf;
    if leaves > 0.0 {
        let part = (b.leaf / leaves) as f32;
        for (mine, other) in a.green.iter_mut().zip(b.green) {
            *mine += (other - *mine) * part;
        }
    }
    a.leaf += b.leaf;
    a.flesh += b.flesh;
    a.wood += b.wood;
    a.root += b.root;
    a.store += b.store;
    a.age = a.age.max(b.age);
}
