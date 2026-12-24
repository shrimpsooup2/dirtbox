//! The world: shared state plus the systems that advance it.

use std::time::{Duration, Instant};

use dirtbox_chemistry::{
    Biosphere, Environment, LifeParams, Milestone, MutationRates, SeaCarbon, Seawater,
    moles_per_bar,
};
use dirtbox_climate::{Climate, ClimateParams, StepInputs, StepMode};
use dirtbox_core::consts::FREEZING_FRESH;
use dirtbox_core::lineage::LineageId;
use dirtbox_core::{Calendar, PlanetClock, Rng, SimTime, TimeModel};
use dirtbox_geology::{GenerateOptions, Geology};
use dirtbox_grid::CellId;
use dirtbox_grid::GeodesicGrid;
use dirtbox_organism::animal::{AnimalContext, AnimalGenome, AnimalParams, Animals};
use dirtbox_organism::{PlantGenome, Vegetation, VegetationParams};
use dirtbox_planet::{Brush, PlanetParams, Preset, Terrain};

use crate::hash::StateHasher;
use crate::schedule::{Cadence, Clock, Slot, StepContext, System};
use crate::settings::{EvolutionSettings, MutationBoost};

mod tectonics;

pub use tectonics::{GeologySystem, Landscape};

#[derive(Clone, Debug)]
pub struct WorldConfig {
    pub seed: u64,
    pub time: TimeModel,
    pub planet: PlanetParams,
    /// Start with frozen oceans and snow-covered land.
    pub start_frozen: bool,
    pub climate: ClimateParams,
    /// Whether to register the climate system (tests of the scheduler alone
    /// switch it off).
    pub run_climate: bool,
    /// Geodesic subdivision for environment fields (10n² + 2 cells).
    pub grid_subdivision: u32,
    /// Where the landscape comes from.
    pub landscape: Landscape,
    pub evolution: EvolutionSettings,
    /// Whether to register the life system (chemistry and microbes).
    pub run_life: bool,
    /// Start life when the world is built: base bacteria at the vents, or
    /// where the air has oxygen already, today's kinds of microbe.
    pub seed_life: bool,
    pub life: LifeParams,
    /// Natural mutation rates of microbes, before the player's multipliers.
    pub mutation_rates: MutationRates,
    pub vegetation: VegetationParams,
    pub animals: AnimalParams,
}

impl Default for WorldConfig {
    fn default() -> Self {
        Self::from_preset(Preset::EarthModern)
    }
}

impl WorldConfig {
    pub fn from_preset(preset: Preset) -> Self {
        let planet = preset.params();
        Self {
            seed: 0,
            time: TimeModel::default(),
            landscape: Landscape::Tectonic(GenerateOptions::for_planet(&planet)),
            planet,
            start_frozen: preset.starts_frozen(),
            climate: ClimateParams::default(),
            run_climate: true,
            grid_subdivision: 32, // 10,242 cells, ~240 km apart on Earth
            evolution: EvolutionSettings::default(),
            run_life: true,
            seed_life: true,
            life: LifeParams::default(),
            mutation_rates: MutationRates::default(),
            vegetation: VegetationParams::default(),
            animals: AnimalParams::default(),
        }
    }
}

/// Everything systems read and write. Organisms, fields and pools are added
/// here by later phases.
pub struct WorldState {
    seed: u64,
    now: SimTime,
    time_model: TimeModel,
    calendar: Calendar,
    planet_clock: PlanetClock,
    evolution: EvolutionSettings,
    planet: PlanetParams,
    climate_mode: StepMode,
    mutation_rates: MutationRates,
    /// How many times faster than the geologic clock the plates move.
    tectonic_speed: f64,
    pub grid: GeodesicGrid,
    pub terrain: Terrain,
    /// Plates, crust and mantle, unless the landscape is fixed.
    pub geology: Option<Geology>,
    pub climate: Climate,
    /// Carbon dissolved in the seas, which trade it with the air.
    pub sea_carbon: SeaCarbon,
    pub life: Biosphere,
    pub vegetation: Vegetation,
    pub animals: Animals,
}

impl WorldState {
    pub fn seed(&self) -> u64 {
        self.seed
    }

    pub fn now(&self) -> SimTime {
        self.now
    }

    pub fn time_model(&self) -> &TimeModel {
        &self.time_model
    }

    /// Day and year lengths, derived from the planet's orbit and rotation.
    pub fn calendar(&self) -> &Calendar {
        &self.calendar
    }

    pub fn evolution(&self) -> &EvolutionSettings {
        &self.evolution
    }

    pub fn planet(&self) -> &PlanetParams {
        &self.planet
    }

    pub fn climate_mode(&self) -> StepMode {
        self.climate_mode
    }

    /// Microbial mutation rates with the player's multipliers applied.
    pub fn mutation_rates(&self) -> MutationRates {
        self.mutation_rates.scaled(
            self.evolution.mutation_multiplier,
            self.evolution.structural_multiplier,
        )
    }

    pub fn planet_seconds(&self) -> f64 {
        self.planet_clock.planet_seconds_at(self.now)
    }

    pub fn geologic_years(&self) -> f64 {
        self.calendar.years(self.planet_seconds()) * self.time_model.geologic_acceleration
    }

    /// A random stream for one entity in one domain at the current tick.
    pub fn rng(&self, domain: u64, entity: u64) -> Rng {
        Rng::stream(self.seed, domain, entity, self.now.quanta())
    }

    pub fn hash_into(&self, h: &mut StateHasher) {
        h.write_u64(self.seed);
        h.write_u64(self.now.quanta());
        h.write_f64(self.planet_seconds());
        h.write_f64(self.planet_clock.season_speed());
        h.write_u64(self.grid.cell_count() as u64);
        h.write_f64(self.evolution.mutation_multiplier);
        h.write_f64(self.evolution.structural_multiplier);
        h.write_u64(match self.evolution.boost {
            MutationBoost::Environmental => 0,
            MutationBoost::Fixed => 1,
        });
        h.write_f64(self.planet.atmosphere.co2);
        h.write_f64(self.sea_carbon.carbon);
        h.write_f64(self.sea_carbon.alkalinity);
        for i in 0..self.grid.cell_count() {
            h.write_f64(self.terrain.elevation[i]);
            h.write_f64(self.climate.temperature[i]);
            h.write_f64(self.climate.vapour[i]);
            h.write_f64(self.climate.aloft[i]);
            h.write_f64(self.climate.sea_ice[i]);
            for snow in self.climate.glaciers.snow[i] {
                h.write_f64(snow);
            }
            h.write_f64(self.climate.glaciers.ice[i]);
            h.write_f64(self.climate.salt.lake[i]);
            h.write_f64(self.climate.salt.sea_surface(i));
            let land = &self.climate.land;
            for store in [
                &land.topsoil,
                &land.subsoil,
                &land.water_table,
                &land.frost,
                &land.thaw,
                &land.channel,
                &land.lake,
                &self.climate.lakes.ice,
                &self.climate.lakes.top,
                &self.climate.lakes.deep,
                &self.climate.lakes.surface,
                &self.climate.lakes.river,
                &self.climate.lakes.river_ice,
            ] {
                h.write_f64(store[i]);
            }
        }
        h.write_f64(self.planet.atmosphere.o2);
        h.write_f64(self.planet.atmosphere.ch4);
        if let Some(g) = &self.geology {
            h.write_f64(self.tectonic_speed);
            g.hash_words(&mut |w| h.write_u64(w));
        }
        self.life.hash_words(&mut |w| h.write_u64(w));
        self.vegetation.hash_words(&mut |w| h.write_u64(w));
        self.animals.hash_words(&mut |w| h.write_u64(w));
    }

    /// Advances the climate over `[start, start + dt)` of planet time.
    pub fn step_climate(&mut self, start: f64, dt: f64) {
        let geologic_rate = self.time_model.geologic_acceleration / self.calendar.year_length;
        let report = self.climate.step(&StepInputs {
            grid: &self.grid,
            planet: &self.planet,
            terrain: &self.terrain,
            start,
            dt,
            mode: self.climate_mode,
            geologic_rate,
        });
        self.planet.atmosphere.co2 = (self.planet.atmosphere.co2 + report.co2_change).max(0.0);
        self.book_rock_carbon(report.outgassed, report.weathered);
        // The deep sea turns over in centuries, so it keeps geologic time.
        let (water, open) = self.seawater();
        self.planet.atmosphere.co2 += self.sea_carbon.breathe(
            &water,
            self.planet.atmosphere.co2,
            moles_per_bar(&self.planet),
            open,
            dt * geologic_rate.max(1.0 / self.calendar.year_length),
        );
    }

    /// The water of all the seas, as their surface is now, and the share of
    /// that surface that is free of ice.
    pub fn seawater(&self) -> (Seawater, f64) {
        let c = &self.climate;
        let (mut all, mut open, mut warmth) = (0.0, 0.0, 0.0);
        for (i, area) in c.geometry().area.iter().enumerate() {
            if self.terrain.ocean_mask()[i] {
                all += area;
                if !c.is_ice_covered(i as CellId) {
                    open += area;
                    warmth += area * c.temperature[i];
                }
            }
        }
        let (mass, salt) = c
            .salt
            .seas
            .iter()
            .fold((0.0, 0.0), |(m, s), sea| (m + sea.water, s + sea.salt));
        let water = Seawater {
            mass,
            temperature: if open > 0.0 {
                warmth / open
            } else {
                FREEZING_FRESH
            },
            salinity: if mass > 0.0 { salt / mass } else { 0.0 },
        };
        (water, if all > 0.0 { open / all } else { 0.0 })
    }

    /// Gives the seas the carbon they would hold after ages under the present
    /// air: for new worlds, and where the player changes the air or the sea.
    pub(crate) fn settle_sea_carbon(&mut self) {
        let (water, _) = self.seawater();
        self.sea_carbon = if water.mass > 0.0 {
            SeaCarbon::settled(&water, self.planet.atmosphere.co2)
        } else {
            SeaCarbon::default()
        };
    }

    /// Advances chemistry and microbes over `[start, start + dt)` of planet
    /// time and applies their gas exchange to the atmosphere.
    pub fn step_life(&mut self, start: f64, dt: f64) {
        let geologic_years = dt / self.calendar.year_length * self.time_model.geologic_acceleration;
        let rates = self.mutation_rates();
        let env = Environment {
            grid: &self.grid,
            terrain: &self.terrain,
            climate: &self.climate,
            planet: &self.planet,
            start,
        };
        let change = self.life.step(&env, dt, geologic_years, &rates);
        let plants = self.vegetation.step(
            &env,
            &mut self.life,
            dt,
            geologic_years,
            self.evolution.mutation_multiplier,
            self.evolution.structural_multiplier,
        );
        change.apply(&mut self.planet);
        plants.apply(&mut self.planet);
        self.dress_land(start + dt);
    }

    /// Hands the climate the plants' leaves and roots as they are at `now`,
    /// planet time in seconds.
    fn dress_land(&mut self, now: f64) {
        let phase = now / self.planet.year_seconds();
        let climate = &mut self.climate;
        self.vegetation
            .dress(phase, &mut climate.canopy, &mut climate.roots);
    }

    /// Plants one lineage of a producer genome in each of `cells` (seeding
    /// tool), drawing its carbon from the air.
    pub fn introduce_plants(&mut self, cells: &[CellId], genome: PlantGenome, biomass: f64) {
        let now = self.planet_seconds();
        let env = Environment {
            grid: &self.grid,
            terrain: &self.terrain,
            climate: &self.climate,
            planet: &self.planet,
            start: now,
        };
        self.vegetation.introduce(&env, cells, genome, biomass);
        self.vegetation.take_pending().apply(&mut self.planet);
        self.vegetation
            .refresh_stats(self.climate.geometry(), &self.terrain);
        self.dress_land(now);
    }

    /// Steps the animals due at `now` (sim clock) and applies their breath
    /// to the atmosphere.
    pub fn step_animals(&mut self, now: SimTime) {
        let ctx = AnimalContext {
            grid: &self.grid,
            terrain: &self.terrain,
            climate: &self.climate,
            planet: &self.planet,
            now: now.quanta(),
            planet_seconds: self.planet_clock.planet_seconds_at(now),
            plant_rate: self.vegetation.params.time_lapse * self.time_model.season_speed,
            microbe_rate: self.time_model.season_speed,
            finest: self.time_model.finest_step,
            coarsest: self.time_model.coarsest_step,
            mutation_multiplier: self.evolution.mutation_multiplier,
            structural_multiplier: self.evolution.structural_multiplier,
            alone: false,
        };
        let change = self
            .animals
            .step(&ctx, &mut self.vegetation, &mut self.life);
        change.apply(&mut self.planet);
    }

    /// Puts `count` young adults of a new animal lineage in `cells` (seeding
    /// tool), drawing their bodies' carbon and nitrogen from the air. Use
    /// [`World::introduce_animals`] so that the animals' clock runs.
    pub fn introduce_animals(
        &mut self,
        cells: &[CellId],
        genome: AnimalGenome,
        count: usize,
    ) -> LineageId {
        let ctx = AnimalContext {
            grid: &self.grid,
            terrain: &self.terrain,
            climate: &self.climate,
            planet: &self.planet,
            now: self.now.quanta(),
            planet_seconds: self.planet_seconds(),
            plant_rate: self.vegetation.params.time_lapse * self.time_model.season_speed,
            microbe_rate: self.time_model.season_speed,
            finest: self.time_model.finest_step,
            coarsest: self.time_model.coarsest_step,
            mutation_multiplier: self.evolution.mutation_multiplier,
            structural_multiplier: self.evolution.structural_multiplier,
            alone: false,
        };
        let (id, change) = self.animals.introduce(&ctx, cells, genome, count);
        change.apply(&mut self.planet);
        id
    }

    /// Steps `animals` that are not of this world until `until` on a clock of
    /// their own, which starts at zero now, while the world around them stands
    /// still. Each of them stands for itself alone, so they hardly leave a
    /// trace. For trials (see [`crate::nursery`]); neither what they take nor
    /// what they leave is booked.
    pub fn step_apart(&mut self, animals: &mut Animals, until: SimTime) {
        while let Some(now) = animals.next_due().filter(|&q| q <= until.quanta()) {
            let (ctx, (vegetation, life)) = self.apart(SimTime::from_quanta(now));
            animals.step(&ctx, vegetation, life);
        }
    }

    /// Sets down `count` animals among `animals` that are not of this world.
    pub fn release(
        &mut self,
        animals: &mut Animals,
        cells: &[CellId],
        genome: AnimalGenome,
        count: usize,
        now: SimTime,
    ) -> LineageId {
        let (ctx, _) = self.apart(now);
        animals.introduce(&ctx, cells, genome, count).0
    }

    fn apart(&mut self, now: SimTime) -> (AnimalContext<'_>, (&mut Vegetation, &mut Biosphere)) {
        let ctx = AnimalContext {
            grid: &self.grid,
            terrain: &self.terrain,
            climate: &self.climate,
            planet: &self.planet,
            now: now.quanta(),
            planet_seconds: self.planet_clock.planet_seconds_at(self.now)
                + now.seconds() * self.time_model.season_speed,
            plant_rate: self.vegetation.params.time_lapse * self.time_model.season_speed,
            microbe_rate: self.time_model.season_speed,
            finest: self.time_model.finest_step,
            coarsest: self.time_model.coarsest_step,
            mutation_multiplier: self.evolution.mutation_multiplier,
            structural_multiplier: self.evolution.structural_multiplier,
            alone: true,
        };
        (ctx, (&mut self.vegetation, &mut self.life))
    }

    /// Plant years per planet year (see `VegetationParams::time_lapse`).
    pub fn set_vegetation_time_lapse(&mut self, years: f64) {
        self.vegetation.params.time_lapse = years.clamp(1.0, 200.0);
    }

    /// Introduces a population of any genome into one cell, drawing its
    /// carbon from the air. Returns the new strain's id.
    pub fn introduce_strain(
        &mut self,
        cell: CellId,
        genome: dirtbox_chemistry::Genome,
        biomass: f64,
    ) -> dirtbox_chemistry::StrainId {
        let now = self.planet_seconds();
        let id = self
            .life
            .introduce(self.climate.geometry(), cell, genome, biomass, now);
        self.life.take_pending().apply(&mut self.planet);
        id
    }

    /// Starts life with what the air allows: see [`Biosphere::seed`]. Returns
    /// the cells seeded.
    pub fn seed_life(&mut self) -> Vec<CellId> {
        let now = self.planet_seconds();
        let cells = self
            .life
            .seed(&self.grid, &self.terrain, &self.climate, &self.planet, now);
        let pending = self.life.take_pending();
        pending.apply(&mut self.planet);
        cells
    }

    /// First sim time strictly after `now` that lands on a multiple of the
    /// cadence's period.
    fn next_due(&self, cadence: Cadence, now: SimTime) -> SimTime {
        let period = cadence.period;
        let due = match cadence.clock {
            Clock::Sim => {
                let k = (now.seconds() / period).floor() + 1.0;
                SimTime::from_seconds_ceil(k * period)
            }
            Clock::Planet => {
                let k = (self.planet_clock.planet_seconds_at(now) / period).floor() + 1.0;
                self.planet_clock.sim_time_reaching(k * period)
            }
            Clock::Geologic => {
                let accel = self.time_model.geologic_acceleration;
                let years = self
                    .calendar
                    .years(self.planet_clock.planet_seconds_at(now))
                    * accel;
                let k = (years / period).floor() + 1.0;
                let planet_seconds = k * period / accel * self.calendar.year_length;
                self.planet_clock.sim_time_reaching(planet_seconds)
            }
        };
        due.max(SimTime(now.quanta() + 1))
    }
}

/// Runs the climate on the planet clock: hourly steps with day and night, or
/// day-long steps with daily-mean sunlight for fast running.
pub struct ClimateSystem;

impl System for ClimateSystem {
    fn name(&self) -> &'static str {
        "climate"
    }

    fn cadence(&self, state: &WorldState) -> Cadence {
        Cadence::planet_seconds(match state.climate_mode {
            StepMode::Diurnal => 3_600.0,
            StepMode::DailyMean => state.calendar.day_length.min(86_400.0),
        })
    }

    fn run(&mut self, state: &mut WorldState, ctx: &StepContext) {
        let dt = ctx.elapsed_planet_seconds;
        if dt <= 0.0 {
            return;
        }
        state.step_climate(ctx.planet_seconds - dt, dt);
    }
}

/// Runs the animals on the sim clock (design §12.3): each steps at its own
/// level, 0.25–16 s; the system ticks at the finest level anyone is on, and
/// coarser steppers only step on their own boundaries.
pub struct AnimalSystem;

impl System for AnimalSystem {
    fn name(&self) -> &'static str {
        "animals"
    }

    fn cadence(&self, state: &WorldState) -> Cadence {
        let level = state
            .animals
            .finest_level()
            .map(dirtbox_core::StepLevel::new)
            .unwrap_or(state.time_model.coarsest_step);
        Cadence::sim_seconds(level.seconds())
    }

    fn run(&mut self, state: &mut WorldState, ctx: &StepContext) {
        state.step_animals(ctx.now);
    }
}

/// Runs chemistry and microbes once per planet day (design §12.3: strain
/// fields step at planet-day resolution in fast eras).
pub struct LifeSystem;

/// How often the biosphere steps, planet seconds.
pub const LIFE_STEP: f64 = 86_400.0;

impl System for LifeSystem {
    fn name(&self) -> &'static str {
        "life"
    }

    fn cadence(&self, _: &WorldState) -> Cadence {
        Cadence::planet_seconds(LIFE_STEP)
    }

    fn run(&mut self, state: &mut WorldState, ctx: &StepContext) {
        let dt = ctx.elapsed_planet_seconds;
        if dt > 0.0 {
            state.step_life(ctx.planet_seconds - dt, dt);
        }
    }
}

pub struct World {
    state: WorldState,
    slots: Vec<Slot>,
}

impl World {
    pub fn new(config: WorldConfig) -> Result<Self, String> {
        Self::build(config, 0.0, &mut |_| {})
    }

    /// Builds a world and settles its climate for `spin_up_years` (on a
    /// coarse grid, then mapped to the full one). `progress` reports 0–1.
    pub fn with_spin_up(
        config: WorldConfig,
        spin_up_years: f64,
        progress: &mut dyn FnMut(f64),
    ) -> Result<Self, String> {
        Self::build(config, spin_up_years, progress)
    }

    fn build(
        config: WorldConfig,
        spin_up_years: f64,
        progress: &mut dyn FnMut(f64),
    ) -> Result<Self, String> {
        config.time.validate()?;
        config.evolution.validate()?;
        config.planet.validate()?;
        if !(1..=512).contains(&config.grid_subdivision) {
            return Err("grid subdivision must be 1–512".into());
        }
        let grid = GeodesicGrid::new(config.grid_subdivision);
        let years = spin_up_years.round();
        // Share of the work that goes into growing the landscape.
        let part = match config.landscape {
            Landscape::Tectonic(_) if years > 0.0 => 0.7,
            Landscape::Tectonic(_) => 1.0,
            Landscape::Noise => 0.0,
        };
        let (geology, terrain) = match &config.landscape {
            Landscape::Tectonic(options) => {
                let (g, t) =
                    Geology::generate(&grid, &config.planet, config.seed, options, &mut |f| {
                        progress(part * f)
                    });
                (Some(g), t)
            }
            Landscape::Noise => (None, Terrain::generate(&grid, &config.planet, config.seed)),
        };
        let climate = dirtbox_climate::spin_up(
            &grid,
            &config.planet,
            &terrain,
            config.climate.clone(),
            config.start_frozen,
            years,
            &mut |f| progress(part + (1.0 - part) * f),
        );
        let calendar = config.planet.calendar();
        let life = Biosphere::new(
            &grid,
            &terrain,
            &climate,
            &config.planet,
            config.life,
            config.seed,
        );
        let vegetation = Vegetation::new(grid.cell_count(), config.vegetation, config.seed);
        let animals = Animals::new(config.animals, config.seed);
        let mut state = WorldState {
            seed: config.seed,
            now: SimTime::ZERO,
            planet_clock: PlanetClock::new(config.time.season_speed),
            time_model: config.time,
            calendar,
            evolution: config.evolution,
            planet: config.planet,
            climate_mode: StepMode::Diurnal,
            mutation_rates: config.mutation_rates,
            tectonic_speed: 1.0,
            grid,
            terrain,
            geology,
            climate,
            sea_carbon: SeaCarbon::default(),
            life,
            vegetation,
            animals,
        };
        state.settle_sea_carbon();
        let ice = state.ice_volume();
        if let Some(g) = &mut state.geology {
            g.count_ice(ice);
        }
        state.follow_volcanoes();
        if config.seed_life {
            state.seed_life();
        }
        let mut world = Self {
            state,
            slots: Vec::new(),
        };
        if config.run_climate {
            world.add_system(Box::new(ClimateSystem));
        }
        if config.run_life {
            world.add_system(Box::new(LifeSystem));
        }
        if world.state.geology.is_some() {
            world.add_system(Box::new(GeologySystem));
        }
        Ok(world)
    }

    pub fn state(&self) -> &WorldState {
        &self.state
    }

    pub fn state_mut(&mut self) -> &mut WorldState {
        &mut self.state
    }

    pub fn add_system(&mut self, system: Box<dyn System>) {
        let cadence = system.cadence(&self.state);
        assert!(
            cadence.period.is_finite() && cadence.period > 0.0,
            "{}: period must be > 0",
            system.name()
        );
        let now = self.state.now;
        self.slots.push(Slot {
            next_due: self.state.next_due(cadence, now),
            last_run: now,
            last_run_planet: self.state.planet_seconds(),
            system,
        });
    }

    pub fn system_names(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.slots.iter().map(|s| s.system.name())
    }

    /// Recomputes when each planet- and geologic-clock system is next due
    /// (after the clock or calendar changed).
    fn reschedule(&mut self) {
        let now = self.state.now;
        for slot in &mut self.slots {
            let cadence = slot.system.cadence(&self.state);
            if cadence.clock != Clock::Sim {
                slot.next_due = self.state.next_due(cadence, now);
            }
        }
    }

    /// Changes the season speed from now on. Planet time stays continuous.
    pub fn set_season_speed(&mut self, season_speed: f64) -> Result<(), String> {
        if !(season_speed.is_finite() && season_speed > 0.0) {
            return Err(format!("season speed must be > 0, got {season_speed}"));
        }
        let now = self.state.now;
        self.state.planet_clock.set_season_speed(now, season_speed);
        self.state.time_model.season_speed = season_speed;
        self.reschedule();
        Ok(())
    }

    /// Switches between hourly (day and night) and daily-mean climate steps.
    pub fn set_climate_mode(&mut self, mode: StepMode) {
        if self.state.climate_mode != mode {
            self.state.climate_mode = mode;
            self.reschedule();
        }
    }

    /// Replaces the planet's parameters while the world runs (orbit, star,
    /// atmosphere, rotation…). Planet time carries on; the calendar follows
    /// the new orbit. Changing the radius rescales the climate's geometry.
    pub fn set_planet(&mut self, planet: PlanetParams) -> Result<(), String> {
        planet.validate()?;
        if planet.body.radius() != self.state.planet.body.radius() {
            self.state.climate.set_radius(
                &self.state.grid,
                &self.state.terrain,
                planet.body.radius(),
            );
        }
        if planet.terrain.ocean_salinity != self.state.planet.terrain.ocean_salinity {
            let salt = &mut self.state.climate.salt;
            salt.set_sea_salinity(planet.terrain.ocean_salinity);
        }
        if let Some(g) = &mut self.state.geology {
            g.set_planet(&self.state.grid, &self.state.planet, &planet);
        }
        let old = std::mem::replace(&mut self.state.planet, planet);
        let new = &self.state.planet;
        self.state.calendar = new.calendar();
        if (
            old.atmosphere.co2,
            old.body.radius(),
            old.terrain.ocean_salinity,
        ) != (
            new.atmosphere.co2,
            new.body.radius(),
            new.terrain.ocean_salinity,
        ) || old.body.gravity() != new.body.gravity()
        {
            self.state.settle_sea_carbon();
        }
        self.state.follow_volcanoes();
        self.reschedule();
        Ok(())
    }

    /// Changes the player's evolution-speed settings; takes effect immediately.
    pub fn set_evolution(&mut self, evolution: EvolutionSettings) -> Result<(), String> {
        evolution.validate()?;
        self.state.evolution = evolution;
        Ok(())
    }

    /// Starts life with what the air allows: see [`Biosphere::seed`]. Returns
    /// the cells seeded.
    pub fn seed_life(&mut self) -> Vec<CellId> {
        self.state.seed_life()
    }

    /// Puts `count` young adults of a new animal lineage in `cells` and
    /// starts the animals' clock if it isn't running. Returns the lineage.
    pub fn introduce_animals(
        &mut self,
        cells: &[CellId],
        genome: AnimalGenome,
        count: usize,
    ) -> LineageId {
        let id = self.state.introduce_animals(cells, genome, count);
        if !self.system_names().any(|n| n == "animals") {
            self.add_system(Box::new(AnimalSystem));
        } else {
            // The clock may be idling at a coarse pace; let it pick up the
            // newcomers' levels.
            let now = self.state.now;
            for slot in &mut self.slots {
                if slot.system.name() == "animals" {
                    let cadence = slot.system.cadence(&self.state);
                    slot.next_due = slot.next_due.min(self.state.next_due(cadence, now));
                }
            }
        }
        id
    }

    /// Runs until `milestone` is reached, `max_years` planet years pass, or
    /// `budget` of wall time is spent. Returns whether it was reached.
    pub fn run_until_milestone(
        &mut self,
        milestone: Milestone,
        max_years: f64,
        budget: Option<Duration>,
    ) -> bool {
        let started = Instant::now();
        let year_sim = self.state.calendar.year_length / self.state.time_model.season_speed;
        let end = SimTime::from_seconds_ceil(self.state.now.seconds() + max_years * year_sim);
        // A day at a time, so the check (and the budget) is honoured often.
        let chunk = LIFE_STEP / self.state.time_model.season_speed;
        while !self.state.life.has_reached(milestone) && self.state.now < end {
            if budget.is_some_and(|b| started.elapsed() >= b) {
                break;
            }
            let next = SimTime::from_seconds_ceil(self.state.now.seconds() + chunk).min(end);
            self.run_until(next);
        }
        self.state.life.has_reached(milestone)
    }

    /// When the next system is due, if any.
    pub fn next_event(&self) -> Option<SimTime> {
        self.slots.iter().map(|s| s.next_due).min()
    }

    /// Runs every system due up to and including `end`, then leaves the clock
    /// at `end`. Returns the number of system runs.
    pub fn run_until(&mut self, end: SimTime) -> u64 {
        self.run_until_within(end, None).0
    }

    /// Like [`run_until`](Self::run_until), but stops early once `budget` of
    /// wall time has been spent. Returns the number of system runs and the
    /// sim time actually reached (≤ `end`).
    pub fn run_until_within(&mut self, end: SimTime, budget: Option<Duration>) -> (u64, SimTime) {
        let started = Instant::now();
        let mut runs = 0;
        while let Some(t) = self.next_event().filter(|&t| t <= end) {
            if budget.is_some_and(|b| started.elapsed() >= b) {
                return (runs, self.state.now);
            }
            self.state.now = t;
            let planet_seconds = self.state.planet_seconds();
            let geologic_years = self.state.geologic_years();
            for slot in &mut self.slots {
                if slot.next_due != t {
                    continue;
                }
                let ctx = StepContext {
                    now: t,
                    sim_seconds: t.seconds(),
                    planet_seconds,
                    geologic_years,
                    elapsed_sim_seconds: t.seconds() - slot.last_run.seconds(),
                    elapsed_planet_seconds: planet_seconds - slot.last_run_planet,
                };
                slot.system.run(&mut self.state, &ctx);
                slot.last_run = t;
                slot.last_run_planet = planet_seconds;
                slot.next_due = self.state.next_due(slot.system.cadence(&self.state), t);
                runs += 1;
            }
        }
        self.state.now = self.state.now.max(end);
        (runs, self.state.now)
    }

    pub fn state_hash(&self) -> u64 {
        let mut h = StateHasher::default();
        self.state.hash_into(&mut h);
        for slot in &self.slots {
            h.write_bytes(slot.system.name().as_bytes());
            h.write_u64(slot.next_due.quanta());
        }
        h.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::{Arc, Mutex};

    type Log = Arc<Mutex<Vec<(&'static str, u64, f64)>>>;

    struct Probe {
        name: &'static str,
        cadence: Cadence,
        log: Log,
    }

    impl System for Probe {
        fn name(&self) -> &'static str {
            self.name
        }
        fn cadence(&self, _: &WorldState) -> Cadence {
            self.cadence
        }
        fn run(&mut self, state: &mut WorldState, ctx: &StepContext) {
            let draw = state.rng(1, 0).f64();
            self.log
                .lock()
                .unwrap()
                .push((self.name, ctx.now.quanta(), draw));
        }
    }

    fn world_with(seed: u64, probes: &[(&'static str, Cadence)]) -> (World, Log) {
        let log: Log = Arc::default();
        let mut w = World::new(WorldConfig {
            seed,
            grid_subdivision: 2,
            landscape: Landscape::Noise,
            run_climate: false,
            run_life: false,
            ..Default::default()
        })
        .unwrap();
        for &(name, cadence) in probes {
            w.add_system(Box::new(Probe {
                name,
                cadence,
                log: log.clone(),
            }));
        }
        (w, log)
    }

    fn one_sim_day() -> SimTime {
        SimTime::from_seconds_ceil(86_400.0)
    }

    #[test]
    fn planet_hour_system_runs_every_fifty_sim_seconds_at_default_speed() {
        let (mut w, log) = world_with(1, &[("hourly", Cadence::planet_seconds(3600.0))]);
        let runs = w.run_until(one_sim_day());
        assert_eq!(runs, 86_400 / 50);
        let log = log.lock().unwrap();
        assert_eq!(log[0].1, SimTime::from_seconds_ceil(50.0).quanta());
        assert_eq!(w.state().now(), one_sim_day());
    }

    #[test]
    fn simultaneous_systems_run_in_registration_order() {
        let (mut w, log) = world_with(
            1,
            &[
                ("b", Cadence::sim_seconds(10.0)),
                ("a", Cadence::sim_seconds(5.0)),
            ],
        );
        w.run_until(SimTime::from_seconds_ceil(10.0));
        let names: Vec<_> = log.lock().unwrap().iter().map(|e| e.0).collect();
        assert_eq!(names, ["a", "b", "a"]);
    }

    #[test]
    fn same_seed_same_run_different_seed_different_run() {
        let probes = [
            ("fast", Cadence::sim_seconds(0.25)),
            ("hourly", Cadence::planet_seconds(3600.0)),
            ("geo", Cadence::geologic_years(1.0)),
        ];
        let run = |seed| {
            let (mut w, log) = world_with(seed, &probes);
            w.run_until(SimTime::from_seconds_ceil(600.0));
            let log = log.lock().unwrap().clone();
            (w.state_hash(), log)
        };
        let (h1, l1) = run(7);
        let (h2, l2) = run(7);
        let (_, l3) = run(8);
        assert_eq!(h1, h2);
        assert_eq!(l1, l2);
        assert_ne!(l1, l3);
    }

    #[test]
    fn geologic_cadence_follows_acceleration() {
        let (mut w, _) = world_with(1, &[("geo", Cadence::geologic_years(1.0))]);
        let year_end = {
            let s = w.state();
            let year_sim_seconds = s.calendar().year_length / s.time_model().season_speed;
            SimTime::from_seconds_ceil(year_sim_seconds)
        };
        let runs = w.run_until(year_end);
        assert_eq!(runs, 1_000);
    }

    #[test]
    fn changing_season_speed_reschedules_planet_systems() {
        let (mut w, log) = world_with(1, &[("hourly", Cadence::planet_seconds(3600.0))]);
        w.run_until(SimTime::from_seconds_ceil(100.0)); // runs at 50 s and 100 s
        w.set_season_speed(1.0).unwrap(); // a planet hour is now an hour
        w.run_until(SimTime::from_seconds_ceil(100.0 + 3600.0));
        let times: Vec<f64> = log
            .lock()
            .unwrap()
            .iter()
            .map(|e| e.1 as f64 * 0.25)
            .collect();
        assert_eq!(times, [50.0, 100.0, 3700.0]);
    }

    #[test]
    fn elapsed_time_is_reported_per_system() {
        struct Check;
        impl System for Check {
            fn name(&self) -> &'static str {
                "check"
            }
            fn cadence(&self, _: &WorldState) -> Cadence {
                Cadence::planet_seconds(3600.0)
            }
            fn run(&mut self, _: &mut WorldState, ctx: &StepContext) {
                assert!((ctx.elapsed_planet_seconds - 3600.0).abs() < 1e-6);
                assert!((ctx.elapsed_sim_seconds - 50.0).abs() < 1e-9);
            }
        }
        let mut w = World::new(WorldConfig {
            grid_subdivision: 1,
            landscape: Landscape::Noise,
            run_climate: false,
            ..Default::default()
        })
        .unwrap();
        w.add_system(Box::new(Check));
        assert_eq!(w.run_until(SimTime::from_seconds_ceil(500.0)), 10);
    }

    #[test]
    fn climate_runs_on_the_planet_clock_and_is_deterministic() {
        let config = WorldConfig {
            grid_subdivision: 6,
            landscape: Landscape::Noise,
            run_life: false,
            ..Default::default()
        };
        let run = || {
            let mut w = World::new(config.clone()).unwrap();
            // Two planet days at the default season speed (40 sim-minutes).
            let runs = w.run_until(SimTime::from_seconds_ceil(2_400.0));
            (runs, w.state_hash())
        };
        let (runs, h1) = run();
        assert_eq!(runs, 48, "hourly climate steps");
        assert_eq!(run().1, h1);
        let mut w = World::new(config).unwrap();
        w.set_climate_mode(StepMode::DailyMean);
        assert_eq!(w.run_until(SimTime::from_seconds_ceil(2_400.0)), 2);
    }

    #[test]
    fn budgeted_runs_stop_early_and_resume() {
        let mut w = World::new(WorldConfig {
            grid_subdivision: 8,
            landscape: Landscape::Noise,
            ..Default::default()
        })
        .unwrap();
        let end = SimTime::from_seconds_ceil(86_400.0 * 30.0);
        let (_, reached) = w.run_until_within(end, Some(Duration::from_millis(1)));
        assert!(reached < end);
        assert!(w.state().now() == reached);
    }

    #[test]
    fn planet_edits_and_terraforming_apply_live() {
        let mut w = World::new(WorldConfig {
            grid_subdivision: 8,
            landscape: Landscape::Noise,
            ..Default::default()
        })
        .unwrap();
        let mut planet = w.state().planet().clone();
        planet.orbit.semi_major_axis = 1.5;
        w.set_planet(planet).unwrap();
        assert!(w.state().calendar().year_length > 1.8 * 365.0 * 86_400.0);
        let mut bad = w.state().planet().clone();
        bad.orbit.eccentricity = 2.0;
        assert!(w.set_planet(bad).is_err());

        let before = w.state().terrain.ocean_fraction(&w.state().grid);
        w.set_sea_level(300.0);
        assert!(w.state().terrain.ocean_fraction(&w.state().grid) > before);
        let centre = w.state().grid.position(0);
        let changed = w.apply_brush(&Brush {
            mode: dirtbox_planet::BrushMode::Raise,
            centre,
            radius: 0.3,
            amount: 2_000.0,
        });
        assert!(!changed.is_empty());
        w.run_until(SimTime::from_seconds_ceil(1_200.0));
        assert!(w.state().climate.temperature.iter().all(|t| t.is_finite()));
    }
}
