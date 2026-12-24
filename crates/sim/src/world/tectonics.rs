//! Geology in the world: the crust moves on the geologic clock, weathers
//! under the simulated climate, and trades carbon with the air.

use dirtbox_geology::{Geology, Weather};

use super::*;

/// Where a world's landscape comes from.
#[derive(Clone, Debug, PartialEq)]
pub enum Landscape {
    /// Grown by plate tectonics, which carry on as the world runs.
    Tectonic(GenerateOptions),
    /// Random noise that never changes by itself. Quick to make.
    Noise,
}

impl Default for Landscape {
    fn default() -> Self {
        Landscape::Tectonic(GenerateOptions::default())
    }
}

/// How often the geology steps, geologic years.
const GEOLOGY_STEP: f64 = 1_000.0;
/// Longest stretch of a time jump under one unchanging climate, Myr.
const JUMP_STRETCH: f64 = 10.0;
/// Warming per doubling of CO₂ assumed when a jump looks for the balance
/// between volcanoes and weathering, K. Only a first guess: the climate then
/// runs, and the next stretch corrects it.
const JUMP_SENSITIVITY: f64 = 3.0;
/// Weathering grows by this much per degree, K⁻¹ (as in the climate).
const WEATHERING_SLOPE: f64 = 0.09;

/// Runs the geology once per thousand geologic years.
pub struct GeologySystem;

impl System for GeologySystem {
    fn name(&self) -> &'static str {
        "geology"
    }

    fn cadence(&self, _: &WorldState) -> Cadence {
        Cadence::geologic_years(GEOLOGY_STEP)
    }

    fn run(&mut self, state: &mut WorldState, ctx: &StepContext) {
        let years = state.calendar.years(ctx.elapsed_planet_seconds)
            * state.time_model.geologic_acceleration
            * state.tectonic_speed;
        if years > 0.0 {
            state.step_geology(years * 1e-6);
        }
    }
}

impl WorldState {
    /// How many times faster than the rest of the geologic clock the plates
    /// move.
    pub fn tectonic_speed(&self) -> f64 {
        self.tectonic_speed
    }

    /// The simulated climate as the rocks feel it: a year's runoff and mean
    /// temperature.
    pub fn weather(&self) -> Weather {
        let year = self.climate.stats.last_year.as_ref();
        let n = self.grid.cell_count();
        let temperature: Vec<f64> = (0..n)
            .map(|i| match year {
                Some(y) => y.annual_mean_temperature(i),
                None => self.climate.temperature[i],
            })
            .collect();
        let area = &self.climate.geometry().area;
        let total: f64 = area.iter().sum();
        Weather {
            // kg m⁻² s⁻¹ of water to m per (Earth) year, the unit of
            // geologic time.
            runoff: self
                .grid
                .cells()
                .map(|c| self.climate.annual_runoff(c) * 3.155_76e7 / 1_000.0)
                .collect(),
            mean_temperature: temperature
                .iter()
                .zip(area)
                .map(|(t, a)| t * a)
                .sum::<f64>()
                / total,
            temperature,
            ice: (0..n).map(|i| self.climate.glaciers.water(i)).collect(),
            ice_volume: self.ice_volume(),
        }
    }

    /// Water lying on land as snow and ice, m³.
    pub fn ice_volume(&self) -> f64 {
        let area = &self.climate.geometry().area;
        area.iter()
            .enumerate()
            .map(|(i, a)| self.climate.glaciers.water(i) * a / 1_000.0)
            .sum()
    }

    /// Advances the geology by `myr` million years under today's climate.
    pub fn step_geology(&mut self, myr: f64) {
        let Some(mut geology) = self.geology.take() else {
            return;
        };
        let weather = self.weather();
        let before = self.terrain.clone();
        let changed = if self.climate.params.carbon_cycle {
            // Volcanic CO₂ reaches the air through the climate's carbon
            // cycle, at the rate set below.
            geology
                .advance(&self.grid, &self.planet, &mut self.terrain, &weather, myr)
                .changed
        } else {
            geology.advance_closed(&self.grid, &self.planet, &mut self.terrain, &weather, myr);
            true
        };
        self.geology = Some(geology);
        self.follow_volcanoes();
        if changed {
            self.ground_moved(&before);
        }
    }

    /// Sets the strength of volcanism that chemistry and climate see.
    pub(super) fn follow_volcanoes(&mut self) {
        if let Some(g) = &self.geology {
            self.planet.terrain.tectonic_activity = self
                .planet
                .interior
                .activity_override
                .unwrap_or(g.stats.activity);
        }
    }

    /// Tells everything that lives on the ground that it changed.
    pub(super) fn ground_moved(&mut self, before: &Terrain) {
        self.climate
            .terrain_changed(&self.grid, &self.planet, before, &self.terrain);
        self.life.terrain_changed(&self.terrain);
    }

    /// Enters CO₂ that volcanoes let out and weathering took up (bar) in the
    /// rock's carbon account.
    pub(super) fn book_rock_carbon(&mut self, outgassed: f64, weathered: f64) {
        let mol = moles_per_bar(&self.planet);
        if let Some(g) = &mut self.geology {
            g.mantle.carbon -= outgassed * mol;
            g.take_carbon(weathered * mol);
        }
    }

    /// Moves the air's CO₂ toward the level at which weathering would keep up
    /// with the volcanoes, as it does within a few hundred thousand years.
    fn balance_carbon(&mut self) {
        let supply = self.planet.terrain.tectonic_activity;
        let uptake = self
            .climate
            .weathering(&self.grid, &self.terrain, &self.planet);
        if supply <= 0.0 || uptake <= 0.0 {
            return;
        }
        let doublings = (supply / uptake).ln() / (WEATHERING_SLOPE * JUMP_SENSITIVITY);
        let old = self.planet.atmosphere.co2.max(1e-6);
        // At most three doublings at a time: the guess is only good nearby,
        // and the climate runs again before the next.
        let new = (old * doublings.clamp(-3.0, 3.0).exp2()).min(50.0);
        self.planet.atmosphere.co2 = new;
        // The sea follows, and limestone with it.
        let held = self.sea_carbon.carbon;
        self.settle_sea_carbon();
        let rise = new - old + (self.sea_carbon.carbon - held) / moles_per_bar(&self.planet);
        self.book_rock_carbon(rise.max(0.0), (-rise).max(0.0));
    }
}

impl World {
    /// Lets the plates move `speed` times faster than the geologic clock
    /// (1–10,000). Life and the carbon cycle keep their own pace.
    pub fn set_tectonic_speed(&mut self, speed: f64) {
        self.state.tectonic_speed = speed.clamp(1.0, 10_000.0);
    }

    /// Jumps the geology `myr` million years ahead: plates drift, mountains
    /// rise and wear down, and the climate settles again after every stretch.
    /// Living things are carried over as they are. `progress` reports 0–1.
    pub fn jump_geology(&mut self, myr: f64, progress: &mut dyn FnMut(f64)) {
        const SETTLE_YEARS: f64 = 4.0;
        let s = &mut self.state;
        if s.geology.is_none() || myr <= 0.0 {
            return;
        }
        let quakes = s.geology.as_mut().unwrap().quakes_logged;
        s.geology.as_mut().unwrap().quakes_logged = false;
        let stretches = (myr / JUMP_STRETCH).ceil();
        for k in 0..stretches as usize {
            // Everything volcanoes let out during the jump weathers away
            // again; only the balance shifts.
            let mut geology = s.geology.take().unwrap();
            let weather = s.weather();
            let before = s.terrain.clone();
            let step = myr / stretches;
            geology.advance_closed(&s.grid, &s.planet, &mut s.terrain, &weather, step);
            s.geology = Some(geology);
            s.follow_volcanoes();
            s.ground_moved(&before);
            if s.climate.params.carbon_cycle {
                s.balance_carbon();
            }
            // The seas gather salt all the while.
            s.climate.age_salt(&s.planet, &s.terrain, step * 1e6);
            let icy = s.climate.summary(&s.grid, &s.terrain).ice_fraction > 0.8;
            let settled = dirtbox_climate::spin_up(
                &s.grid,
                &s.planet,
                &s.terrain,
                s.climate.params.clone(),
                icy,
                SETTLE_YEARS,
                &mut |f| progress((k as f64 + 0.3 + 0.7 * f) / stretches),
            );
            let old = std::mem::replace(&mut s.climate, settled);
            s.climate.canopy = old.canopy;
            s.climate.roots = old.roots;
            s.climate.salt.keep_seas(&old.salt);
        }
        s.geology.as_mut().unwrap().quakes_logged = quakes;
        progress(1.0);
    }

    /// Starts plate tectonics on a world whose landscape came from noise.
    pub fn start_geology(&mut self) {
        let s = &mut self.state;
        if s.geology.is_some() {
            return;
        }
        s.geology = Some(Geology::from_terrain(
            &s.grid, &s.planet, &s.terrain, s.seed,
        ));
        s.follow_volcanoes();
        self.add_system(Box::new(GeologySystem));
    }

    /// Lets the player's tools act on the geology and carries what they
    /// change to the rest of the world. Does nothing without geology.
    fn with_geology<T>(
        &mut self,
        act: impl FnOnce(&mut Geology, &GeodesicGrid, &PlanetParams, &mut Terrain) -> T,
    ) -> Option<T> {
        let s = &mut self.state;
        let mut geology = s.geology.take()?;
        let before = s.terrain.clone();
        let out = act(&mut geology, &s.grid, &s.planet, &mut s.terrain);
        s.geology = Some(geology);
        s.follow_volcanoes();
        s.ground_moved(&before);
        Some(out)
    }

    /// Pulls the plate at `cell` along `bearing` (radians clockwise from
    /// north) for `myr` million years.
    pub fn nudge_plate(&mut self, cell: CellId, bearing: f64, myr: f64) {
        self.with_geology(|g, grid, _, _| g.nudge(grid, cell, bearing, myr));
    }

    /// Tears the plate at `cell` along `bearing`. Returns whether it tore.
    pub fn split_plate(&mut self, cell: CellId, bearing: f64, myr: f64) -> bool {
        self.with_geology(|g, grid, planet, terrain| {
            g.split_plate(grid, planet, terrain, cell, bearing, myr)
        })
        .unwrap_or(false)
    }

    /// Starts a hotspot of `strength` (1 = middling) under `cell`.
    pub fn add_hotspot(&mut self, cell: CellId, strength: f64, myr: f64) {
        self.with_geology(|g, grid, _, _| g.add_hotspot(grid, cell, strength, myr));
    }

    /// Sends up a plume head with `volume` km³ of lava.
    pub fn flood_basalt(&mut self, cell: CellId, volume: f64) {
        self.with_geology(|g, grid, _, _| g.flood_basalt(grid, cell, volume));
    }

    /// Erupts `volume` km³ of magma at `cell`; its CO₂ goes into the air.
    pub fn supervolcano(&mut self, cell: CellId, volume: f64) {
        let gas = self.with_geology(|g, grid, planet, terrain| {
            g.supervolcano(grid, planet, terrain, cell, volume)
        });
        if let Some(mol) = gas {
            let bar = mol / moles_per_bar(&self.state.planet);
            self.state.planet.atmosphere.co2 += bar;
            self.state.book_rock_carbon(bar, 0.0);
        }
    }

    /// Terraforms with a brush. Returns the cells that changed.
    pub fn apply_brush(&mut self, brush: &Brush) -> Vec<CellId> {
        let s = &mut self.state;
        let before = s.terrain.clone();
        let changed = s.terrain.apply_brush(&s.grid, brush);
        if !changed.is_empty() {
            let ice = s.ice_volume();
            if let Some(g) = &mut s.geology {
                g.match_terrain(&s.grid, &s.planet, &mut s.terrain, ice);
            }
            s.ground_moved(&before);
            s.settle_sea_carbon();
        }
        changed
    }

    /// Moves the sea level, flooding or draining the planet.
    pub fn set_sea_level(&mut self, level: f64) {
        let s = &mut self.state;
        let before = s.terrain.clone();
        let ice = s.ice_volume();
        match &mut s.geology {
            Some(g) => g.set_sea_level(&s.grid, &s.planet, &mut s.terrain, level, ice),
            None => s.terrain.set_sea_level(&s.grid, level),
        }
        s.ground_moved(&before);
        s.settle_sea_carbon();
    }
}
