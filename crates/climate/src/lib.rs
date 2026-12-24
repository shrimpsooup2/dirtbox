//! Climate on the geodesic grid (design §4): an energy-balance model with a
//! gray greenhouse, circulation-cell winds, a water cycle with clouds, snow
//! and sea ice, rivers and lakes, and an optional carbon–silicate cycle.
//!
//! One step, of any length (an hour or a day of planet time), does:
//! 1. **Column physics** per cell: sunlight, albedo, clouds, greenhouse,
//!    evaporation and an implicit energy balance (stable for long steps).
//! 2. **Transport** by the wind: water vapour (conservative upwind, with rain
//!    forming as it goes) and heat (advective upwind).
//! 3. **Diffusion** of heat by weather eddies (implicit, conjugate
//!    gradients) and by ocean currents (between ocean cells).
//! 4. **Phase changes**: sea ice forming and melting, snowmelt.
//! 5. **Hydrology**: soils, groundwater, wetlands, rivers and lakes ([`land`]).
//!
//! Everything is in SI units. Water is conserved exactly, including an ocean
//! reservoir; transport conserves energy.

// The kernels update several per-cell arrays together; an index loop is the
// clearest way to write that.
#![allow(clippy::needless_range_loop)]

pub mod ice;
pub mod lakes;
pub mod land;
pub mod physics;
pub mod salt;
pub mod stats;
pub mod tides;
pub mod transport;
pub mod wind;

use dirtbox_core::Vec3;
use dirtbox_core::consts::{
    CP_AIR, CP_FRESH_WATER, CP_SEA_WATER, EARTH_GRAVITY, EARTH_ROTATION_RATE, FREEZING_FRESH,
    FRESH_WATER_DENSITY, ICE_DENSITY, LATENT_FUSION, LATENT_VAPORISATION, R_AIR, SEA_WATER_DENSITY,
};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{
    EARTH_EROSION, PlanetParams, Terrain, Tides, daily_mean_insolation, instantaneous_insolation,
};

pub use dirtbox_planet::Drainage;
pub use ice::Glaciers;
pub use lakes::Lakes;
pub use land::{CANOPY_BREATHES, LandWater, ROOTS_COPE, Roots, TOPSOIL, table_within};
pub use salt::Salt;
pub use stats::{ClimateZone, MonthlyStats, YearSummary};
pub use tides::Coasts;
pub use wind::CirculationSummary;

use physics::*;
pub use transport::Geometry;

/// Albedo of a closed plant canopy.
const ALBEDO_VEGETATION: f64 = 0.14;

/// Length of a geologic year (Earth's), s.
const GEOLOGIC_YEAR: f64 = 3.155_76e7;
/// Pace of ice while a new world's climate settles: its ice sheets should
/// start near their balance.
const SPIN_UP_ICE: f64 = 10_000.0;

/// Age of a new world's lakes, years: how long they have been gathering salt.
/// Swings of the climate drown or dry out most lakes in less than an ice age.
const LAKE_AGE: f64 = 50_000.0;

/// How often the circulation is recomputed, planet s.
const WIND_INTERVAL: f64 = 6.0 * 3600.0;

/// Distance over which condensation heating spreads at 45° on Earth, m. It
/// goes as the Rossby radius: spin holds warm air in place, and near the
/// equator, where it hardly does, heat spreads up to `LATENT_REACH`.
const LATENT_LENGTH: f64 = 300e3;
const LATENT_REACH: f64 = 1500e3;
/// Speed of the passing gusts that the mean winds leave out, m s⁻¹.
const GUSTS: f64 = 5.0;
/// Deepest layer of a lake that warms and cools with the air, m.
const LAKE_MIXED_LAYER: f64 = 15.0;
/// Time that heat stays aloft before weather brings it down, s.
const ALOFT_TIME: f64 = 5.0 * 86_400.0;

/// How sunlight is applied each step.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepMode {
    /// Instantaneous sunlight: day and night (use steps of about an hour).
    Diurnal,
    /// Sunlight averaged over each rotation (use steps of about a day). Much
    /// faster for spinning up a climate or running decades.
    DailyMean,
}

/// Tunable parameters. Defaults are calibrated against modern Earth.
#[derive(Clone, Debug, PartialEq)]
pub struct ClimateParams {
    /// Depth of the ocean surface layer that exchanges heat with the air, m.
    pub ocean_mixed_layer: f64,
    /// Heat capacity of the land surface skin, J m⁻² K⁻¹.
    pub land_heat_capacity: f64,
    /// Heat capacity of a snow-covered sea-ice surface, J m⁻² K⁻¹.
    pub ice_heat_capacity: f64,
    /// Share of the air column's heat capacity that moves with the surface.
    pub boundary_layer_fraction: f64,
    /// Eddy diffusivity of the atmosphere at Earth's rotation rate, m² s⁻¹.
    pub atmosphere_diffusivity: f64,
    /// Effective diffusivity of ocean heat transport, m² s⁻¹.
    pub ocean_diffusivity: f64,
    pub albedo_ocean: f64,
    pub albedo_land_dry: f64,
    pub albedo_land_wet: f64,
    pub albedo_snow: f64,
    pub albedo_sea_ice: f64,
    /// Bare glacier ice, from which summer has taken the snow.
    pub albedo_glacier: f64,
    pub albedo_cloud: f64,
    /// Thermal conductivity of sea ice, W m⁻¹ K⁻¹.
    pub ice_conductivity: f64,
    /// Sea ice thicker than this covers the water (switches the surface), m.
    pub ice_cover_thickness: f64,
    /// Bulk transfer coefficient for evaporation.
    pub evaporation_coefficient: f64,
    /// Relative humidity at which neutral air starts to rain.
    pub rain_humidity: f64,
    /// Time for excess vapour to rain out, planet s.
    pub rain_timescale: f64,
    /// Time scale of light background rain at saturation, planet s.
    pub background_rain_timescale: f64,
    /// Temperature drop with height at Earth gravity, K m⁻¹.
    pub lapse_rate: f64,
    pub wind_speed_scale: f64,
    /// Run the carbon–silicate cycle (volcanic CO₂ vs. weathering).
    pub carbon_cycle: bool,
    /// Volcanic outgassing at Earth's tectonic activity, bar of CO₂ per
    /// geologic year.
    pub outgassing: f64,
}

impl Default for ClimateParams {
    fn default() -> Self {
        Self {
            ocean_mixed_layer: 50.0,
            land_heat_capacity: 6.0e5,
            ice_heat_capacity: 6.0e5,
            boundary_layer_fraction: 0.1,
            atmosphere_diffusivity: 1.5e6,
            ocean_diffusivity: 5.0e4,
            albedo_ocean: 0.06,
            albedo_land_dry: 0.28,
            albedo_land_wet: 0.18,
            albedo_snow: 0.65,
            albedo_sea_ice: 0.55,
            albedo_glacier: 0.45,
            albedo_cloud: 0.33,
            ice_conductivity: 2.0,
            ice_cover_thickness: 0.3,
            evaporation_coefficient: 1.3e-3,
            rain_humidity: 0.85,
            rain_timescale: 3.0 * 3600.0,
            background_rain_timescale: 8.0 * 86_400.0,
            lapse_rate: 6.5e-3,
            wind_speed_scale: 1.0,
            carbon_cycle: false,
            outgassing: 6.0e-8,
        }
    }
}

/// Mean runoff from Earth's land, kg m⁻² s⁻¹ (~1.2 × 10⁹ kg/s in all), Earth's
/// land area and its whole surface, m².
const EARTH_RUNOFF: f64 = 8.05e-6;
const EARTH_LAND_AREA: f64 = 1.49e14;
const EARTH_AREA: f64 = 5.1e14;
/// Weathering of a whole Earth over what its land would do if rain and
/// erosion were spread evenly. Most land is too dry or too flat to weather
/// much, and wet mountains do most of the work. Mean of six simulated Earths
/// (0.11–0.32).
const PATCHINESS: f64 = 0.235;

/// Inputs for one climate step.
pub struct StepInputs<'a> {
    pub grid: &'a GeodesicGrid,
    pub planet: &'a PlanetParams,
    pub terrain: &'a Terrain,
    /// Planet time at the start of the step, s.
    pub start: f64,
    /// Step length, planet s.
    pub dt: f64,
    pub mode: StepMode,
    /// Geologic years per planet second (for the carbon cycle).
    pub geologic_rate: f64,
}

/// What a step changed outside the climate itself.
#[derive(Clone, Copy, Debug, Default)]
pub struct StepReport {
    /// Change in atmospheric CO₂ partial pressure from the carbon cycle, bar:
    /// `outgassed` − `weathered`.
    pub co2_change: f64,
    /// CO₂ from volcanoes, and CO₂ that weathering turned into limestone, bar.
    pub outgassed: f64,
    pub weathered: f64,
    pub diffusion_iterations: usize,
    pub advection_substeps: usize,
}

/// Global numbers for display and tests.
#[derive(Clone, Copy, Debug, Default)]
pub struct GlobalSummary {
    pub mean_temperature: f64,
    pub min_temperature: f64,
    pub max_temperature: f64,
    /// Fraction of the surface under sea ice or thick snow.
    pub ice_fraction: f64,
    pub cloud_fraction: f64,
    pub planetary_albedo: f64,
    /// Mean precipitation, mm per Earth day.
    pub precipitation: f64,
    pub column_water: f64,
    /// Mean absorbed sunlight and outgoing infrared, W m⁻².
    pub absorbed: f64,
    pub outgoing: f64,
}

/// Water in each of the planet's stores, kg.
#[derive(Clone, Copy, Debug, Default)]
pub struct Reservoirs {
    pub sea: f64,
    pub sea_ice: f64,
    pub glaciers: f64,
    pub snow: f64,
    pub ground: f64,
    pub soil: f64,
    pub fresh_lakes: f64,
    pub salt_lakes: f64,
    pub rivers: f64,
    pub air: f64,
}

impl Reservoirs {
    /// Each store's name and water, kg, largest on Earth first.
    pub fn named(&self) -> [(&'static str, f64); 10] {
        [
            ("Sea", self.sea),
            ("Glaciers", self.glaciers),
            ("Groundwater", self.ground),
            ("Salt lakes", self.salt_lakes),
            ("Fresh lakes", self.fresh_lakes),
            ("Sea ice", self.sea_ice),
            ("Soil", self.soil),
            ("Air", self.air),
            ("Snow", self.snow),
            ("Rivers", self.rivers),
        ]
    }

    pub fn total(&self) -> f64 {
        self.named().iter().map(|s| s.1).sum()
    }
}

/// Water saltier than this is not fresh, kg/kg.
pub const FRESH: f64 = 3.0e-3;

pub struct Climate {
    pub params: ClimateParams,
    geo: Geometry,
    radius: f64,

    /// Near-surface air / surface temperature, K.
    pub temperature: Vec<f64>,
    /// Water vapour column, kg m⁻².
    pub vapour: Vec<f64>,
    /// Heat of condensation still high in the air, J m⁻².
    pub aloft: Vec<f64>,
    /// Sea ice thickness, m.
    pub sea_ice: Vec<f64>,
    /// Snow and glaciers on land.
    pub glaciers: Glaciers,
    /// Years that ice lives through in each year of weather, if not the pace
    /// of the geologic clock.
    pub ice_pace: Option<f64>,
    /// Water on and under the land: soils, groundwater, rivers and lakes.
    pub land: LandWater,
    /// Ice and layers of the lakes.
    pub lakes: Lakes,

    /// Salt in the seas, lakes and rivers.
    pub salt: Salt,
    /// Tides along the coasts, and the pull that raises them.
    pub coasts: Coasts,
    tides: Tides,

    // Diagnostics from the last step.
    pub wind: Vec<Vec3>,
    pub ascent: Vec<f64>,
    pub insolation: Vec<f64>,
    pub albedo: Vec<f64>,
    pub cloud: Vec<f64>,
    /// Outgoing infrared at the top of the atmosphere, W m⁻².
    pub olr: Vec<f64>,
    /// Precipitation rate, kg m⁻² s⁻¹.
    pub precipitation: Vec<f64>,
    /// Evaporation rate, kg m⁻² s⁻¹.
    pub evaporation: Vec<f64>,
    /// Leaf area index of the vegetation on each cell (m² of leaves per m²),
    /// set by the producers. Plants darken the land and pump soil water into
    /// the air.
    pub canopy: Vec<f64>,
    /// How that canopy draws water out of the ground.
    pub roots: Vec<Roots>,
    /// Water that sunlit leaves with wide open pores would have lost to the
    /// air in the last step, per m² of leaves, kg m⁻² s⁻¹.
    pub thirst: Vec<f64>,
    pub circulation: CirculationSummary,
    orographic: Vec<f64>,
    storminess: Vec<f64>,
    time_since_wind: f64,

    pub stats: MonthlyStats,
    drainage: Drainage,
    time_since_routing: f64,
    /// Water in the ocean relative to the start, kg. Lets the water budget
    /// close exactly.
    ocean_water: f64,
}

impl Climate {
    /// A climate near equilibrium for the planet, or frozen over.
    pub fn new(
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        terrain: &Terrain,
        params: ClimateParams,
        frozen: bool,
    ) -> Self {
        let n = grid.cell_count();
        let radius = planet.body.radius();
        let g = planet.body.gravity();
        let lapse = params.lapse_rate * g / EARTH_GRAVITY;
        let guess = initial_temperature(grid, planet);
        let temperature: Vec<f64> = grid
            .cells()
            .map(|c| {
                let t = guess[c as usize] - lapse * terrain.height_above_sea(c).max(0.0);
                if frozen { t.min(230.0) } else { t }
            })
            .collect();
        let freezing = salt::freezing(planet.terrain.ocean_salinity);
        let sea_ice = grid
            .cells()
            .map(|c| {
                let t = temperature[c as usize];
                if !terrain.is_ocean(c) {
                    0.0
                } else if frozen {
                    3.0
                } else if t < freezing - 5.0 {
                    1.5
                } else {
                    0.0
                }
            })
            .collect();
        // Snow builds up from the water cycle; dry worlds stay bare.
        let mut glaciers = Glaciers::new(n);
        if frozen {
            for c in grid.cells().filter(|&c| !terrain.is_ocean(c)) {
                glaciers.snow[c as usize] = [500.0; ice::BANDS];
            }
        }
        let vapour = temperature
            .iter()
            .map(|&t| 0.6 * saturated_column_water(t, g))
            .collect();
        let geo = Geometry::new(grid, radius);
        let drainage = Drainage::build(grid, terrain);
        let mut climate = Self {
            land: LandWater::new(grid, &geo, terrain, &drainage),
            salt: Salt::new(&geo, terrain, planet.terrain.ocean_salinity),
            coasts: Coasts::default(),
            tides: Tides::default(),
            geo,
            radius,
            temperature,
            vapour,
            aloft: vec![0.0; n],
            sea_ice,
            glaciers,
            lakes: Lakes::new(n),
            ice_pace: None,
            wind: vec![Vec3::ZERO; n],
            ascent: vec![0.0; n],
            insolation: vec![0.0; n],
            albedo: vec![0.3; n],
            cloud: vec![0.0; n],
            olr: vec![0.0; n],
            precipitation: vec![0.0; n],
            evaporation: vec![0.0; n],
            canopy: vec![0.0; n],
            roots: vec![Roots::default(); n],
            thirst: vec![0.0; n],
            circulation: CirculationSummary::default(),
            orographic: Vec::new(),
            storminess: vec![1.0; n],
            time_since_wind: 0.0,
            stats: MonthlyStats::new(n),
            drainage,
            time_since_routing: 0.0,
            ocean_water: 0.0,
            params,
        };
        climate.map_tides(planet, terrain);
        climate.stir_lakes(planet, terrain, 0.0);
        climate
    }

    /// Where water flows on land (rebuilt when the terrain changes).
    pub fn drainage(&self) -> &Drainage {
        &self.drainage
    }

    /// Grid geometry in physical units (areas, edge lengths, neighbours).
    pub fn geometry(&self) -> &Geometry {
        &self.geo
    }

    pub fn cell_area(&self, cell: CellId) -> f64 {
        self.geo.area[cell as usize]
    }

    /// Total water in the system, kg (vapour, snow, ice, land water and the
    /// ocean reservoir's change). Constant except for player edits.
    pub fn total_water(&self) -> f64 {
        let cells: f64 = (0..self.temperature.len())
            .map(|i| {
                (self.vapour[i] + self.glaciers.water(i) + self.sea_ice[i] * ICE_DENSITY)
                    * self.geo.area[i]
            })
            .sum();
        cells + self.land.total(&self.geo) + self.ocean_water
    }

    /// Where the planet's water is.
    pub fn reservoirs(&self, terrain: &Terrain) -> Reservoirs {
        let mut r = Reservoirs {
            sea: self.salt.seas.iter().map(|s| s.water - s.salt).sum(),
            ..Default::default()
        };
        let ocean = terrain.ocean_mask();
        for i in 0..ocean.len() {
            let area = self.geo.area[i];
            r.air += self.vapour[i] * area;
            r.sea_ice += self.sea_ice[i] * ICE_DENSITY * area;
            if ocean[i] {
                continue;
            }
            r.glaciers += self.glaciers.ice[i] * area;
            r.snow += self.glaciers.mean_snow(i) * area;
            r.ground += self.land.groundwater(i) * area;
            r.soil += (self.land.topsoil[i] + self.land.subsoil[i]) * area;
            r.rivers += self.land.channel[i];
            if self.salt.lake_salinity[i] > FRESH {
                r.salt_lakes += self.land.lake[i];
            } else {
                r.fresh_lakes += self.land.lake[i];
            }
        }
        r
    }

    /// Snow on the land of a cell, mean, kg m⁻² (water equivalent).
    pub fn snow(&self, i: usize) -> f64 {
        self.glaciers.mean_snow(i)
    }

    pub fn is_ice_covered(&self, cell: CellId) -> bool {
        self.sea_ice[cell as usize] >= self.params.ice_cover_thickness
    }

    /// Heat capacity of each cell's surface layer, J m⁻² K⁻¹.
    fn capacities(&self, terrain: &Terrain, air: f64) -> Vec<f64> {
        let p = &self.params;
        let ocean = SEA_WATER_DENSITY * CP_SEA_WATER * p.ocean_mixed_layer;
        let bl = p.boundary_layer_fraction * air;
        (0..self.temperature.len())
            .map(|i| {
                if terrain.ocean_mask()[i] {
                    if self.sea_ice[i] >= p.ice_cover_thickness {
                        p.ice_heat_capacity + bl
                    } else {
                        ocean
                    }
                } else {
                    // A cell dotted with lakes warms and cools more slowly.
                    let depth = self.land.lake_depth(&self.geo, i).min(LAKE_MIXED_LAYER);
                    p.land_heat_capacity
                        + self.land.lake_share[i] * depth * FRESH_WATER_DENSITY * CP_FRESH_WATER
                        + bl
                }
            })
            .collect()
    }

    pub fn step(&mut self, input: &StepInputs) -> StepReport {
        let grid = input.grid;
        let planet = input.planet;
        let terrain = input.terrain;
        let dt = input.dt;
        let n = grid.cell_count();
        assert_eq!(
            n,
            self.temperature.len(),
            "grid changed without rebuilding the climate"
        );
        let p = self.params.clone();
        let atm = &planet.atmosphere;
        let g = planet.body.gravity();
        let pressure = atm.pressure();
        let air = atm.column_mass(g) * CP_AIR;
        let lapse = p.lapse_rate * g / EARTH_GRAVITY;
        let ocean = terrain.ocean_mask();
        let land_height: Vec<f64> = grid
            .cells()
            .map(|c| {
                if ocean[c as usize] {
                    0.0
                } else {
                    // Ice sheets raise the ground, and so cool themselves.
                    terrain.height_above_sea(c).max(0.0)
                        + ice::height(self.glaciers.ice[c as usize])
                }
            })
            .collect();
        // Cooling from each cell's lowest ground to its highest, K.
        let chill: Vec<f64> = (0..n).map(|i| lapse * self.land.spread(i)).collect();
        let mut report = StepReport::default();

        // --- Sunlight (from every star) ---------------------------------------
        let sun = planet.sun_state(input.start + dt / 2.0);
        let suns = planet.suns(input.start + dt / 2.0);
        let daily = input.mode == StepMode::DailyMean && !planet.rotation.tidally_locked;
        for c in grid.cells() {
            let pos = grid.position(c);
            self.insolation[c as usize] = suns
                .iter()
                .map(|s| {
                    if daily {
                        daily_mean_insolation(s.flux, pos.latitude(), s.declination)
                    } else {
                        instantaneous_insolation(s, pos)
                    }
                })
                .sum();
        }
        // The colour of the light: snow is dark in the near infrared, and the
        // sky scatters blue light most.
        let spectrum = planet.spectrum(input.start + dt / 2.0);
        let snow_factor = spectrum.snow_albedo_factor();
        let rayleigh_factor = spectrum.rayleigh_factor();

        // --- Wind -----------------------------------------------------------
        let mut theta: Vec<f64> = (0..n)
            .map(|i| self.temperature[i] + lapse * land_height[i])
            .collect();
        // The large-scale circulation changes slowly: refresh it every few
        // planet hours rather than every step.
        self.time_since_wind += dt;
        if self.time_since_wind >= WIND_INTERVAL || self.orographic.len() != n {
            self.time_since_wind = 0.0;
            // Vapour near the ground, as the heat it would release per kg of
            // air: q = W·g / (0.35·p) (see `saturated_column_water`).
            let moist_heat: Vec<f64> = (0..n)
                .map(|i| {
                    let share = (self.vapour[i] * g / (0.35 * pressure.max(1.0))).min(1.0);
                    theta[i] + share * LATENT_VAPORISATION / CP_AIR
                })
                .collect();
            let (field, circulation) = wind::compute(&wind::CirculationInputs {
                grid,
                geometry: &self.geo,
                radius: self.radius,
                rotation_rate: planet.rotation_rate(),
                tidally_locked: planet.rotation.tidally_locked,
                sun_direction: sun.direction,
                obliquity: planet.orbit.obliquity,
                theta: &theta,
                moist_heat: &moist_heat,
                land_height: &land_height,
                speed_scale: p.wind_speed_scale,
            });
            self.wind = field.wind;
            self.ascent = field.ascent;
            self.orographic = field.orographic;
            self.storminess = field.storminess;
            self.circulation = circulation;
        }
        let orographic = self.orographic.clone();

        // --- Column physics -------------------------------------------------
        let capacity = self.capacities(terrain, air);
        let rayleigh = rayleigh_albedo(atm) * rayleigh_factor;
        let albedo_snow = p.albedo_snow * snow_factor;
        let albedo_sea_ice = p.albedo_sea_ice * snow_factor;
        let albedo_glacier = p.albedo_glacier * snow_factor;
        let ice_capacity = p.ice_cover_thickness;
        for i in 0..n {
            let t = self.temperature[i];
            let wsat = saturated_column_water(t, g).max(1e-6);
            let rh = (self.vapour[i] / wsat).min(1.5);
            let lift = self.ascent[i] + 0.5 * orographic[i].max(0.0);
            let stratiform = 0.95 * smoothstep(0.05, 0.8, rh) * (0.8 + 0.2 * lift.clamp(-1.0, 1.0));
            // Deep convection (heavy rain) builds thick, bright anvil clouds.
            let rain_mm_day = self.precipitation[i] * 86_400.0;
            let convective = 0.9 * (1.0 - (-rain_mm_day / 20.0).exp());
            let cloud = stratiform.max(convective).min(0.95);
            let cloud_albedo = p.albedo_cloud + 0.2 * convective;
            self.cloud[i] = cloud;

            let leaves = self.canopy.get(i).copied().unwrap_or(0.0);
            let ice_cover = ocean[i] && self.sea_ice[i] >= ice_capacity;
            let surface_albedo = if ocean[i] {
                let f = (self.sea_ice[i] / ice_capacity).clamp(0.0, 1.0);
                p.albedo_ocean + f * (albedo_sea_ice - p.albedo_ocean)
            } else {
                let wet = self.land.surface_wetness(i);
                let bare = p.albedo_land_dry + wet * (p.albedo_land_wet - p.albedo_land_dry);
                let cover = 1.0 - (-0.5 * leaves).exp();
                let ground = bare + cover * (ALBEDO_VEGETATION - bare);
                // Snow on the ground shows less through a canopy.
                let snow_cover = self.glaciers.snow_cover(i, 50.0) * (1.0 - 0.6 * cover);
                let ground = ground + self.land.lake_share[i] * (p.albedo_ocean - ground);
                let ground = ground + self.glaciers.share(i) * (albedo_glacier - ground);
                ground + snow_cover * (albedo_snow - ground)
            };
            let albedo = rayleigh
                + (1.0 - rayleigh)
                    * (cloud * cloud_albedo.max(surface_albedo) + (1.0 - cloud) * surface_albedo);
            self.albedo[i] = albedo;
            let absorbed = self.insolation[i] * (1.0 - albedo);
            let tau = optical_depth(atm, self.vapour[i], cloud);

            // Evaporation and sublimation (kg m⁻² s⁻¹), limited by supply.
            // Gusts dry the ground even where the mean wind is still.
            let speed = self.wind[i].length().hypot(GUSTS);
            let rho_air = pressure / (R_AIR * t);
            let potential = rho_air
                * p.evaporation_coefficient
                * speed
                * saturation_specific_humidity(t, pressure)
                * (1.0 - rh).max(0.0);
            // What evaporates at the present temperature, its latent heat, and
            // the most there is to evaporate.
            let mut drying = land::Drying::default();
            let (wanted, latent, supply) = if ocean[i] {
                if ice_cover {
                    let ice = self.sea_ice[i] * ICE_DENSITY / dt;
                    (0.05 * potential, LATENT_VAPORISATION + LATENT_FUSION, ice)
                } else {
                    let salty = salt::sea_evaporates(self.salt.sea_surface(i), rh);
                    (potential * salty, LATENT_VAPORISATION, f64::INFINITY)
                }
            } else {
                // Snow buries part of the ground, and glaciers seal it off.
                let snowy = self.glaciers.snow_cover(i, 10.0);
                let buried = snowy.max(self.glaciers.share(i));
                let brine = salt::brine_evaporates(self.salt.lake_salinity[i], rh);
                let canopy = (leaves, self.roots[i]);
                drying = self.land.drying(&self.geo, i, potential, brine, canopy, dt);
                drying.shrink(1.0 - buried);
                drying.snow = 0.3 * potential * snowy;
                let wanted = drying.total();
                let snow = if drying.snow > 0.0 {
                    self.glaciers.mean_snow(i) / (drying.snow * dt)
                } else {
                    f64::INFINITY
                };
                let supply = self.land.supply(i, &drying, dt).min(snow).min(1e6) * wanted;
                let melts = drying.snow / wanted.max(1e-30);
                (wanted, LATENT_VAPORISATION + melts * LATENT_FUSION, supply)
            };

            // Implicit energy balance with linearised outgoing radiation (and
            // conduction through sea ice from the water below).
            let glow = outgoing_longwave(t, tau, self.vapour[i], g);
            let mut gain = absorbed - glow.flux;
            let mut stiffness = glow.slope;
            let freezing = self.salt.freezing(i);
            let ice_k = if ice_cover {
                let k = p.ice_conductivity / self.sea_ice[i].max(0.1);
                gain += k * (freezing - t);
                stiffness += k;
                k
            } else {
                0.0
            };
            // Evaporation cools the surface, and a cooler surface evaporates
            // less: over land, whose skin holds little heat, the two must be
            // solved together or a hot day would boil the soil dry and freeze
            // it. `growth` is the change of the flux per kelvin.
            let balance = |flux: f64, growth: f64| {
                t + dt * (gain - latent * flux) / (capacity[i] + dt * (stiffness + latent * growth))
            };
            let growth = wanted * saturation_growth(t);
            let mut new_t = balance(wanted, growth);
            let mut rate = wanted + growth * (new_t - t);
            // `max`: a guard against stores a rounding error below zero.
            let supply = supply.max(0.0);
            if !(0.0..=supply).contains(&rate) {
                rate = rate.clamp(0.0, supply);
                new_t = balance(rate, 0.0);
            }
            if ice_cover {
                self.sea_ice[i] -= rate * dt / ICE_DENSITY;
            } else if ocean[i] {
                self.ocean_water -= rate * dt * self.geo.area[i];
                self.salt.fresh[i] -= rate * dt;
            } else if wanted > 0.0 {
                self.land.dry(&self.geo, i, &drying, rate / wanted, dt);
                self.glaciers.sublimate(i, drying.snow * rate / wanted * dt);
            }
            if !ocean[i] {
                let open_water = potential * (1.0 + saturation_growth(t) * (new_t - t)).max(0.0);
                let dryness = physics::leaf_dryness(new_t, rh, pressure);
                self.thirst[i] = open_water.max(
                    rho_air * p.evaporation_coefficient * speed * physics::WATER_TO_AIR * dryness,
                );
                self.land
                    .note_losses(i, rate, open_water - self.precipitation[i], dt);
            }
            self.vapour[i] += rate * dt;
            self.evaporation[i] = rate;
            if ice_cover {
                // Heat drawn up through the ice freezes more water at its base.
                let conducted = ice_k * (freezing - new_t);
                if conducted > 0.0 {
                    let grow = conducted * dt / (ICE_DENSITY * LATENT_FUSION);
                    self.sea_ice[i] += grow;
                    self.ocean_water -= grow * ICE_DENSITY * self.geo.area[i];
                    self.salt.fresh[i] -= grow * ICE_DENSITY;
                }
            }
            self.temperature[i] = new_t;
            self.olr[i] = glow.flux + glow.slope * (new_t - t);
        }

        // --- Transport by the wind ------------------------------------------
        for i in 0..n {
            theta[i] = self.temperature[i] + lapse * land_height[i];
        }
        let un = transport::edge_velocities(grid, &self.geo, &self.wind);
        let substeps = transport::advection_substeps(&self.geo, &un, dt);
        report.advection_substeps = substeps;
        let sub_dt = dt / substeps as f64;
        let coupling: Vec<f64> = capacity.iter().map(|&c| (air / c).min(1.0)).collect();
        let heat_before: f64 = (0..n)
            .map(|i| capacity[i] * self.geo.area[i] * theta[i])
            .sum();
        let mut rain_mass = vec![0.0; n];
        // Rain and meltwater reaching the ground, kg m⁻².
        let mut landing = vec![0.0; n];
        // Vapour hugs the ground, thinning out over ~2 km as the air cools with
        // height: high ground stands above most of it.
        let open: Vec<f64> = land_height
            .iter()
            .map(|h| (-saturation_growth(280.0) * lapse * h).exp())
            .collect();
        let mut latent_added = 0.0;
        // Latent heat released by condensation, J, spread out after transport.
        let mut latent_heat = vec![0.0; n];
        let rain_keep = 1.0 - (-sub_dt / p.rain_timescale).exp();
        let drizzle_keep = 1.0 - (-sub_dt / p.background_rain_timescale).exp();
        for _ in 0..substeps {
            transport::advect_flux_form(&self.geo, &un, &mut self.vapour, &open, sub_dt);
            transport::advect_advective_form(&self.geo, &un, &mut theta, &coupling, sub_dt);
            for i in 0..n {
                let t = theta[i] - lapse * land_height[i];
                let wsat = saturated_column_water(t, g);
                let threshold =
                    (p.rain_humidity - 0.15 * self.ascent[i] - 0.3 * orographic[i].max(0.0)
                        + 0.1 * (-orographic[i]).max(0.0))
                    .clamp(0.55, 0.97);
                // Large-scale rain above the threshold, plus light background
                // rain (showers and fronts the circulation model doesn't resolve).
                let rh = (self.vapour[i] / wsat.max(1e-9)).min(1.0);
                let excess = (self.vapour[i] - threshold * wsat).max(0.0);
                let condensed = excess * rain_keep + self.vapour[i] * rh.powi(4) * drizzle_keep;
                if condensed <= 0.0 {
                    continue;
                }
                self.vapour[i] -= condensed;
                rain_mass[i] += condensed;
                let mut heat = condensed * LATENT_VAPORISATION;
                if ocean[i] {
                    let snowing = t < FREEZING_FRESH;
                    if self.sea_ice[i] >= ice_capacity && snowing {
                        self.sea_ice[i] += condensed / ICE_DENSITY;
                        heat += condensed * LATENT_FUSION;
                    } else {
                        // Snow melting into open water takes its fusion heat back.
                        self.ocean_water += condensed * self.geo.area[i];
                        self.salt.fresh[i] += condensed;
                    }
                } else {
                    self.salt.fresh[i] += condensed;
                    let rain = self.glaciers.fall(i, condensed, t, chill[i]);
                    landing[i] += rain;
                    heat += (condensed - rain) * LATENT_FUSION;
                }
                latent_heat[i] += heat * self.geo.area[i];
            }
        }
        // Condensation heats the air aloft, which spreads it over hundreds of
        // kilometres before it reaches the surface (conservatively). It warms the whole column of
        // air, which passes it down over days: put on the thin skin of the
        // land at once, one day's storm would bake it and the next freeze it.
        let mut latent_per_area: Vec<f64> =
            (0..n).map(|i| latent_heat[i] / self.geo.area[i]).collect();
        let spin = planet.rotation_rate().abs() / EARTH_ROTATION_RATE;
        let reach: Vec<f64> = grid
            .cells()
            .map(|c| {
                let held = spin * grid.latitude(c).sin().abs() * std::f64::consts::SQRT_2;
                (LATENT_LENGTH / held.max(1e-6)).min(LATENT_REACH)
            })
            .collect();
        transport::smooth_by(&self.geo, &mut latent_per_area, &reach);
        let come_down = 1.0 - (-dt / ALOFT_TIME).exp();
        for i in 0..n {
            let heat = (self.aloft[i] + latent_per_area[i]) * come_down;
            self.aloft[i] += latent_per_area[i] - heat;
            theta[i] += heat / capacity[i];
            latent_added += heat * self.geo.area[i];
        }

        // Advective-form transport is not exactly conservative where the wind
        // converges; return any drift evenly so energy is conserved.
        let heat_after: f64 = (0..n)
            .map(|i| capacity[i] * self.geo.area[i] * theta[i])
            .sum();
        let drift = heat_after - heat_before - latent_added;
        let total_capacity: f64 = (0..n).map(|i| capacity[i] * self.geo.area[i]).sum();
        for t in theta.iter_mut() {
            *t -= drift / total_capacity;
        }
        for i in 0..n {
            self.precipitation[i] = rain_mass[i] / dt;
        }

        // --- Eddy diffusion of heat (implicit) -------------------------------
        let rotation_factor = (EARTH_ROTATION_RATE / planet.rotation_rate().abs().max(1e-12))
            .powi(2)
            .clamp(0.1, 10.0);
        let k_atm = air * p.atmosphere_diffusivity * rotation_factor;
        report.diffusion_iterations =
            transport::diffuse_implicit(&self.geo, &mut theta, &capacity, k_atm, dt);
        // Weather eddies mix moisture as well as heat (conservatively).
        let stirring: Vec<f64> = self
            .storminess
            .iter()
            .map(|s| s * p.atmosphere_diffusivity * rotation_factor)
            .collect();
        transport::mix_columns(&self.geo, &mut self.vapour, &open, &stirring, dt);
        for i in 0..n {
            self.temperature[i] = theta[i] - lapse * land_height[i];
        }

        // --- Ocean heat transport --------------------------------------------
        self.ocean_transport(grid, terrain, dt);

        // --- Phase changes ---------------------------------------------------
        self.phase_changes(terrain, &capacity, &chill, &mut landing);

        // --- Soils, groundwater, rivers and lakes ----------------------------
        self.land.begin(dt, planet.year_seconds());
        for i in 0..n {
            if ocean[i] {
                continue;
            }
            let leaves = self.canopy.get(i).copied().unwrap_or(0.0);
            let celsius = self.temperature[i] - FREEZING_FRESH;
            self.land.freeze(i, celsius, self.glaciers.mean_snow(i), dt);
            self.land.soak(&self.geo, i, landing[i], leaves, dt);
            self.glaciers.pack(i);
        }
        self.glaciers.keep_means(dt, self.land.covered());
        self.time_since_routing += dt;
        let routing_interval = planet.calendar().day_length.min(86_400.0);
        if self.time_since_routing >= routing_interval {
            let since = self.time_since_routing;
            let mut reached = vec![0.0; n];
            self.land
                .route(&self.geo, terrain, &self.drainage, since, &mut reached);
            for (i, water) in reached.into_iter().enumerate() {
                self.ocean_water += water;
                self.salt.fresh[i] += water / self.geo.area[i];
            }
            let clock = (input.geologic_rate * GEOLOGIC_YEAR).max(1.0);
            self.move_ice(planet, terrain, since, self.ice_pace.unwrap_or(clock));
            self.salt.stir(
                &self.geo,
                self.params.ocean_diffusivity,
                since,
                self.land.covered(),
            );
            self.move_salt(planet, terrain, since * clock);
            let tides = planet.tides();
            if tides != self.tides {
                self.map_tides(planet, terrain);
            }
            self.time_since_routing = 0.0;
        }
        self.stir_lakes(planet, terrain, dt);

        // --- Statistics -------------------------------------------------------
        let calendar = planet.calendar();
        let mid = input.start + dt / 2.0;
        let year = (mid / calendar.year_length).floor() as i64;
        self.stats.record(
            year,
            calendar.year_fraction(mid),
            dt,
            &self.temperature,
            &self.precipitation,
            ocean,
        );

        // --- Carbon–silicate cycle -------------------------------------------
        if p.carbon_cycle {
            let years = dt * input.geologic_rate;
            report.outgassed = p.outgassing * planet.terrain.tectonic_activity * years;
            // Guard: weathering cannot take more than the air holds.
            report.weathered = (p.outgassing * self.weathering(grid, terrain, planet) * years)
                .min(planet.atmosphere.co2 + report.outgassed);
            report.co2_change = report.outgassed - report.weathered;
        }
        report
    }

    /// Freezes, stirs and layers the lakes, and warms the rivers, for `dt` seconds.
    fn stir_lakes(&mut self, planet: &PlanetParams, terrain: &Terrain, dt: f64) {
        let pressure = planet.atmosphere.pressure();
        for i in 0..self.temperature.len() {
            let river = if terrain.ocean_mask()[i] {
                0.0
            } else {
                self.land.river(i).depth
            };
            let freezes = salt::freezing(self.salt.river[i]);
            self.lakes.flow(i, river, self.temperature[i], freezes, dt);
            let share = self.land.lake_share[i];
            if terrain.ocean_mask()[i] || share <= 0.0 {
                self.lakes.clear(i);
                continue;
            }
            let t = self.temperature[i];
            let speed = self.wind[i].length().hypot(GUSTS);
            let coldest = |y: &YearSummary| {
                let months = &y.temperature[i];
                months.iter().copied().fold(f32::MAX, f32::min) as f64
            };
            let weather = lakes::Weather {
                depth: self.land.lake_depth(&self.geo, i),
                fetch: (share * self.geo.area[i]).sqrt(),
                temperature: t,
                stress: pressure / (R_AIR * t)
                    * self.params.evaporation_coefficient
                    * speed
                    * speed,
                salinity: self.salt.lake_salinity[i],
                freezing: self.salt.freezing(i),
                gravity: planet.body.gravity(),
                coldest: self.stats.last_year.as_ref().map_or(t, coldest),
            };
            self.lakes.step(i, &weather, dt);
        }
    }

    /// Lets glaciers grow, shrink, flow and calve for `dt` seconds of weather,
    /// in which `pace` times as much time passes for the ice.
    fn move_ice(&mut self, planet: &PlanetParams, terrain: &Terrain, dt: f64, pace: f64) {
        let ocean = terrain.ocean_mask();
        let g = planet.body.gravity();
        let lapse = self.params.lapse_rate * g / EARTH_GRAVITY;
        let before = self.glaciers.ice.clone();
        // Yearly balances mean little before the first year is over.
        if pace > 1.0 && self.land.covered() >= 0.99 * planet.year_seconds() {
            // Guard: a sea can't freeze onto the land faster than 1% of it a
            // step, however fast the clock runs.
            let sea: f64 = (0..ocean.len())
                .filter(|&i| ocean[i])
                .map(|i| -terrain.height_above_sea(i as CellId) * self.geo.area[i])
                .sum::<f64>()
                * SEA_WATER_DENSITY;
            let grows: f64 = (0..ocean.len())
                .map(|i| self.glaciers.balance[i].max(0.0) * self.geo.area[i])
                .sum::<f64>()
                * dt
                * (pace - 1.0);
            let pace = 1.0 + (pace - 1.0) * (0.01 * sea / grows.max(1e-30)).min(1.0);
            for i in 0..ocean.len() {
                if !ocean[i] {
                    let taken = self.glaciers.hasten(i, dt * (pace - 1.0), f64::INFINITY);
                    self.ocean_water -= taken * self.geo.area[i];
                }
            }
        }
        let calved = self
            .glaciers
            .flow(&self.geo, terrain, g / EARTH_GRAVITY, dt * pace);
        for i in 0..ocean.len() {
            if calved[i] > 0.0 {
                self.ocean_water += calved[i];
                self.salt.fresh[i] += calved[i] / pace / self.geo.area[i];
                // Icebergs cool the sea they melt in. The heat given off when
                // their snow fell was that of one year in `pace`.
                let melted = calved[i] / pace / self.geo.area[i];
                if self.sea_ice[i] < self.params.ice_cover_thickness {
                    let layer = SEA_WATER_DENSITY * CP_SEA_WATER * self.params.ocean_mixed_layer;
                    self.temperature[i] -= melted * LATENT_FUSION / layer;
                }
            } else if !ocean[i] {
                // The air over a growing ice sheet cools with its height.
                let rise = ice::height(self.glaciers.ice[i]) - ice::height(before[i]);
                self.temperature[i] -= lapse * rise;
            }
        }
    }

    /// Moves salt through rivers, lakes and seas for `dt` seconds of the
    /// geologic clock.
    fn move_salt(&mut self, planet: &PlanetParams, terrain: &Terrain, dt: f64) {
        let ground = salt::Ground {
            temperature: &self.temperature,
            activity: planet.terrain.tectonic_activity,
            gravity: planet.body.gravity(),
        };
        self.salt
            .carry(&self.geo, terrain, &self.drainage, &self.land, &ground, dt);
    }

    /// Lets `years` pass for the salt alone, with the water flows of the last
    /// year.
    pub fn age_salt(&mut self, planet: &PlanetParams, terrain: &Terrain, years: f64) {
        self.move_salt(planet, terrain, years * GEOLOGIC_YEAR);
    }

    /// Works out how high the tide runs on every coast.
    fn map_tides(&mut self, planet: &PlanetParams, terrain: &Terrain) {
        self.tides = planet.tides();
        let gravity = planet.body.gravity();
        self.coasts = Coasts::map(&self.geo, terrain, &self.land, &self.tides, gravity);
    }

    /// Salinity of the water to be found in a cell, kg/kg: the sea's surface,
    /// the lakes, or else the streams.
    pub fn salinity(&self, terrain: &Terrain, i: usize) -> f64 {
        if terrain.ocean_mask()[i] {
            self.salt.sea_surface(i)
        } else if self.land.lake_share[i] > 0.0 {
            self.salt.lake_salinity[i]
        } else {
            self.salt.ground[i]
        }
    }

    fn ocean_transport(&mut self, grid: &GeodesicGrid, terrain: &Terrain, dt: f64) {
        let p = &self.params;
        let ocean = terrain.ocean_mask();
        let c_ml = SEA_WATER_DENSITY * CP_SEA_WATER * p.ocean_mixed_layer;
        let k = c_ml * p.ocean_diffusivity;
        let ids = grid.neighbour_ids();
        // Explicit substeps sized for stability on the smallest cell.
        let worst = grid
            .cells()
            .map(|c| {
                grid.neighbour_range(c)
                    .map(|e| self.geo.conductance[e])
                    .sum::<f64>()
                    / self.geo.area[c as usize]
            })
            .fold(0.0f64, f64::max);
        let substeps = ((dt * k * worst / c_ml / 0.4).ceil() as usize).max(1);
        let h = dt / substeps as f64;
        let ice_cover = p.ice_cover_thickness;
        for _ in 0..substeps {
            let water_t: Vec<f64> = (0..ocean.len())
                .map(|i| {
                    if self.sea_ice[i] >= ice_cover {
                        self.salt.freezing(i)
                    } else {
                        self.temperature[i]
                    }
                })
                .collect();
            let mut heat = vec![0.0; ocean.len()];
            for c in grid.cells() {
                let i = c as usize;
                if !ocean[i] {
                    continue;
                }
                for e in grid.neighbour_range(c) {
                    let j = ids[e] as usize;
                    if j > i && ocean[j] {
                        let flux = k * self.geo.conductance[e] * (water_t[j] - water_t[i]) * h;
                        heat[i] += flux;
                        heat[j] -= flux;
                    }
                }
            }
            for i in 0..ocean.len() {
                if heat[i] == 0.0 {
                    continue;
                }
                if self.sea_ice[i] >= ice_cover {
                    // Heat arriving under the ice melts it from below (or freezes more).
                    let melt = heat[i] / (ICE_DENSITY * LATENT_FUSION * self.geo.area[i]);
                    let melt = melt.min(self.sea_ice[i]);
                    self.sea_ice[i] -= melt;
                    self.ocean_water += melt * ICE_DENSITY * self.geo.area[i];
                    self.salt.fresh[i] += melt * ICE_DENSITY;
                } else {
                    self.temperature[i] += heat[i] / (c_ml * self.geo.area[i]);
                }
            }
        }
    }

    fn phase_changes(
        &mut self,
        terrain: &Terrain,
        capacity: &[f64],
        chill: &[f64],
        landing: &mut [f64],
    ) {
        let p = &self.params;
        let ocean = terrain.ocean_mask();
        let c_ml = SEA_WATER_DENSITY * CP_SEA_WATER * p.ocean_mixed_layer;
        for i in 0..self.temperature.len() {
            let area = self.geo.area[i];
            if ocean[i] {
                let freezing = self.salt.freezing(i);
                if self.sea_ice[i] >= p.ice_cover_thickness {
                    // Ice surface: melt from the top above 0 °C.
                    if self.temperature[i] > FREEZING_FRESH {
                        let energy = capacity[i] * (self.temperature[i] - FREEZING_FRESH);
                        let melt = (energy / (ICE_DENSITY * LATENT_FUSION)).min(self.sea_ice[i]);
                        self.sea_ice[i] -= melt;
                        self.ocean_water += melt * ICE_DENSITY * area;
                        self.salt.fresh[i] += melt * ICE_DENSITY;
                        self.temperature[i] = FREEZING_FRESH
                            + (energy - melt * ICE_DENSITY * LATENT_FUSION) / capacity[i];
                    }
                    if self.sea_ice[i] < p.ice_cover_thickness {
                        // Broken up: back to open water at the freezing point.
                        self.temperature[i] = freezing;
                    }
                } else {
                    if self.temperature[i] < freezing {
                        let deficit = c_ml * (freezing - self.temperature[i]);
                        let grow = deficit / (ICE_DENSITY * LATENT_FUSION);
                        self.sea_ice[i] += grow;
                        self.ocean_water -= grow * ICE_DENSITY * area;
                        self.salt.fresh[i] -= grow * ICE_DENSITY;
                        self.temperature[i] = freezing;
                    } else if self.sea_ice[i] > 0.0 {
                        let energy = c_ml * (self.temperature[i] - freezing);
                        let melt = (energy / (ICE_DENSITY * LATENT_FUSION)).min(self.sea_ice[i]);
                        self.sea_ice[i] -= melt;
                        self.ocean_water += melt * ICE_DENSITY * area;
                        self.salt.fresh[i] += melt * ICE_DENSITY;
                        self.temperature[i] -= melt * ICE_DENSITY * LATENT_FUSION / c_ml;
                    }
                    if self.sea_ice[i] >= p.ice_cover_thickness {
                        // Frozen over: the surface is now ice, starting at freezing.
                        self.temperature[i] = self.temperature[i].min(freezing);
                    }
                }
            } else {
                landing[i] +=
                    self.glaciers
                        .melt(i, &mut self.temperature[i], chill[i], capacity[i]);
            }
        }
    }

    /// Mean runoff of about the last year, kg m⁻² s⁻¹.
    pub fn annual_runoff(&self, cell: CellId) -> f64 {
        self.land.annual_runoff(cell as usize)
    }

    /// How fast silicate rock takes CO₂ from the air, relative to Earth today
    /// (where it balances volcanoes). Water and warmth dissolve rock, some
    /// rocks faster than others, but only rock that erosion lays bare: on old,
    /// flat ground a thick blanket of spent soil shuts the water out, while
    /// rising mountains keep feeding it fresh rock (West 2012).
    pub fn weathering(&self, grid: &GeodesicGrid, terrain: &Terrain, planet: &PlanetParams) -> f64 {
        let taken: f64 = grid
            .cells()
            .filter(|&c| !terrain.is_ocean(c))
            .map(|c| {
                let i = c as usize;
                let dissolving = self.annual_runoff(c) / EARTH_RUNOFF
                    * (0.09 * (self.temperature[i] - 288.0)).exp()
                    * terrain.weatherability[i];
                let exposed = terrain.erosion[i] / EARTH_EROSION;
                if dissolving <= 0.0 || exposed <= 0.0 {
                    return 0.0;
                }
                2.0 * dissolving * exposed / (dissolving + exposed) * self.geo.area[i]
            })
            .sum();
        // Per planet surface, so that worlds of any size compare.
        taken / (PATCHINESS * EARTH_LAND_AREA * planet.body.surface_area() / EARTH_AREA)
    }

    pub fn summary(&self, grid: &GeodesicGrid, terrain: &Terrain) -> GlobalSummary {
        let mut s = GlobalSummary {
            min_temperature: f64::MAX,
            max_temperature: f64::MIN,
            ..Default::default()
        };
        let total: f64 = self.geo.area.iter().sum();
        for c in grid.cells() {
            let i = c as usize;
            let w = self.geo.area[i] / total;
            let t = self.temperature[i];
            s.mean_temperature += t * w;
            s.min_temperature = s.min_temperature.min(t);
            s.max_temperature = s.max_temperature.max(t);
            let icy = if terrain.is_ocean(c) {
                self.sea_ice[i] >= self.params.ice_cover_thickness
            } else {
                self.glaciers
                    .snow_cover(i, 100.0)
                    .max(self.glaciers.share(i))
                    > 0.5
            };
            if icy {
                s.ice_fraction += w;
            }
            s.cloud_fraction += self.cloud[i] * w;
            s.planetary_albedo += self.albedo[i] * self.insolation[i] * w;
            s.precipitation += self.precipitation[i] * 86_400.0 * w;
            s.column_water += self.vapour[i] * w;
            s.absorbed += self.insolation[i] * (1.0 - self.albedo[i]) * w;
            s.outgoing += self.olr[i] * w;
        }
        let mean_insolation: f64 = grid
            .cells()
            .map(|c| self.insolation[c as usize] * self.geo.area[c as usize] / total)
            .sum();
        if mean_insolation > 0.0 {
            s.planetary_albedo /= mean_insolation;
        }
        s
    }

    /// Keeps the climate consistent after the terrain changed (terraforming,
    /// sea level). Cells that became ocean take their soil water and snow into
    /// the sea; cells that became land turn their sea ice into snow. Rivers
    /// are re-routed.
    pub fn terrain_changed(
        &mut self,
        grid: &GeodesicGrid,
        planet: &PlanetParams,
        before: &Terrain,
        terrain: &Terrain,
    ) {
        // Air temperature follows height: a cell lifted by Δh is Γ·Δh colder
        // (its sea-level-equivalent temperature is unchanged), so new
        // mountains are cold and new basins warm without inventing heat.
        let lapse = self.params.lapse_rate * planet.body.gravity() / EARTH_GRAVITY;
        let land_height = |t: &Terrain, c: CellId| {
            if t.is_ocean(c) {
                0.0
            } else {
                t.height_above_sea(c).max(0.0)
            }
        };
        let was_ocean = before.ocean_mask();
        for c in grid.cells() {
            let i = c as usize;
            let area = self.geo.area[i];
            self.temperature[i] -= lapse * (land_height(terrain, c) - land_height(before, c));
            let now_ocean = terrain.is_ocean(c);
            if now_ocean && !was_ocean[i] {
                self.ocean_water += self.glaciers.water(i) * area;
                self.glaciers.clear(i);
                self.temperature[i] = self.temperature[i].max(self.salt.freezing(i));
            } else if !now_ocean && was_ocean[i] {
                self.glaciers.snow[i] = [self.sea_ice[i] * ICE_DENSITY; ice::BANDS];
                self.sea_ice[i] = 0.0;
            }
        }
        // Re-diagnose last year's climate zones where the ground moved, using
        // the same lapse-rate shift, so the zone map responds at once.
        if let Some(year) = &mut self.stats.last_year {
            for c in grid.cells() {
                let i = c as usize;
                let dh = land_height(terrain, c) - land_height(before, c);
                if dh != 0.0 || was_ocean[i] != terrain.is_ocean(c) {
                    for t in year.temperature[i].iter_mut() {
                        *t -= (lapse * dh) as f32;
                    }
                    year.zones[i] = stats::classify(
                        &year.temperature[i],
                        &year.precipitation[i],
                        terrain.is_ocean(c),
                    );
                }
            }
        }
        self.drainage = Drainage::build(grid, terrain);
        let (gained, kept) = self.land.terrain_changed(
            grid,
            &self.geo,
            was_ocean,
            before.sea_level(),
            terrain,
            &self.drainage,
        );
        self.ocean_water += gained;
        self.salt.terrain_changed(&self.geo, terrain, &kept);
        self.map_tides(planet, terrain);
        // New lakes get their layers.
        self.stir_lakes(planet, terrain, 0.0);
    }
}

/// A rough annual-mean temperature per cell from local radiative balance
/// (including the water-vapour feedback), blended toward the global mean to
/// stand in for heat transport. Gives the climate a head start so it settles
/// within a few years.
fn initial_temperature(grid: &GeodesicGrid, planet: &PlanetParams) -> Vec<f64> {
    let g = planet.body.gravity();
    let year = planet.year_seconds();
    let samples = 24;
    let equilibrium = |q: f64| {
        // Fixed point of T = (Q(1 − α)(1 + ¾τ(T))/σ)^¼ with τ from saturated-ish air.
        let mut t: f64 = 280.0;
        for _ in 0..30 {
            let w = 0.6 * saturated_column_water(t, g);
            let tau = optical_depth(&planet.atmosphere, w, 0.64);
            let next =
                (q * 0.69 * (1.0 + 0.75 * tau) / dirtbox_core::consts::STEFAN_BOLTZMANN).powf(0.25);
            // Capped: a starting guess must not begin inside a runaway greenhouse.
            t = 0.5 * t + 0.5 * next.clamp(40.0, 320.0);
        }
        t
    };
    let local: Vec<f64> = grid
        .cells()
        .map(|c| {
            let pos = grid.position(c);
            let q = (0..samples)
                .map(|k| {
                    planet
                        .suns(year * (k as f64 + 0.5) / samples as f64)
                        .iter()
                        .map(|sun| {
                            if planet.rotation.tidally_locked {
                                instantaneous_insolation(sun, pos)
                            } else {
                                daily_mean_insolation(sun.flux, pos.latitude(), sun.declination)
                            }
                        })
                        .sum::<f64>()
                })
                .sum::<f64>()
                / samples as f64;
            equilibrium(q)
        })
        .collect();
    let total: f64 = grid.cells().map(|c| grid.area(c)).sum();
    let mean: f64 = grid
        .cells()
        .map(|c| local[c as usize] * grid.area(c))
        .sum::<f64>()
        / total;
    local
        .iter()
        .map(|&t| (0.5 * t + 0.5 * mean).max(40.0))
        .collect()
}

fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Brings a new climate close to equilibrium quickly: runs `years` planet
/// years on a coarse grid (daily-mean steps), then maps the result onto the
/// full grid, correcting temperatures for the height differences. The
/// returned climate corresponds to planet time `years × year length`, so use a
/// whole number of years to land back on the starting season.
///
/// `progress` is called with the fraction done (0–1).
pub fn spin_up(
    grid: &GeodesicGrid,
    planet: &PlanetParams,
    terrain: &Terrain,
    params: ClimateParams,
    frozen: bool,
    years: f64,
    progress: &mut dyn FnMut(f64),
) -> Climate {
    const COARSE: u32 = 16;
    let mut fine = Climate::new(grid, planet, terrain, params.clone(), frozen);
    if years <= 0.0 {
        progress(1.0);
        return fine;
    }
    let coarse_grid = GeodesicGrid::new(COARSE.min(grid.subdivision()));
    // Coarse terrain: the mean height of the fine cells that fall in each coarse cell.
    let mut sum = vec![0.0; coarse_grid.cell_count()];
    let mut count = vec![0usize; coarse_grid.cell_count()];
    let mut owner = vec![0 as CellId; grid.cell_count()];
    let mut hint = 0;
    for c in grid.cells() {
        let k = coarse_grid.locate_from(hint, grid.position(c));
        hint = k;
        owner[c as usize] = k;
        sum[k as usize] += terrain.elevation[c as usize];
        count[k as usize] += 1;
    }
    let coarse_elevation: Vec<f64> = coarse_grid
        .cells()
        .map(|k| {
            let i = k as usize;
            if count[i] > 0 {
                sum[i] / count[i] as f64
            } else {
                terrain.elevation[grid.locate(coarse_grid.position(k)) as usize]
            }
        })
        .collect();
    let mut coarse_terrain =
        Terrain::from_elevation(&coarse_grid, coarse_elevation, terrain.sea_level());
    // Its soils and hills follow the erosion of the land it stands for.
    let mut eroded = vec![(0.0, 0.0); coarse_grid.cell_count()];
    for c in grid.cells().filter(|&c| !terrain.is_ocean(c)) {
        let e = &mut eroded[owner[c as usize] as usize];
        *e = (e.0 + terrain.erosion[c as usize], e.1 + 1.0);
    }
    for (e, (sum, count)) in coarse_terrain.erosion.iter_mut().zip(eroded) {
        if count > 0.0 {
            *e = sum / count;
        }
    }
    let mut coarse = Climate::new(&coarse_grid, planet, &coarse_terrain, params, frozen);
    coarse.ice_pace = Some(SPIN_UP_ICE);

    let dt = planet.calendar().day_length.min(86_400.0);
    let steps = (years * planet.year_seconds() / dt).round().max(1.0) as usize;
    let mut t = 0.0;
    for s in 0..steps {
        coarse.step(&StepInputs {
            grid: &coarse_grid,
            planet,
            terrain: &coarse_terrain,
            start: t,
            dt,
            mode: StepMode::DailyMean,
            geologic_rate: 0.0,
        });
        t += dt;
        if s % 16 == 0 {
            progress(s as f64 / steps as f64);
        }
    }

    // Map onto the fine grid.
    let g = planet.body.gravity();
    let lapse = fine.params.lapse_rate * g / EARTH_GRAVITY;
    let land_height = |t: &Terrain, c: CellId| {
        if t.is_ocean(c) {
            0.0
        } else {
            t.height_above_sea(c).max(0.0)
        }
    };
    for c in grid.cells() {
        let i = c as usize;
        let k = owner[i];
        let ki = k as usize;
        let dh = land_height(terrain, c) - land_height(&coarse_terrain, k);
        let t_new = coarse.temperature[ki] - lapse * dh;
        fine.temperature[i] = t_new;
        fine.vapour[i] = coarse.vapour[ki].min(saturated_column_water(t_new, g));
        fine.aloft[i] = coarse.aloft[ki];
        let fine_ocean = terrain.is_ocean(c);
        let coarse_ocean = coarse_terrain.is_ocean(k);
        if fine_ocean {
            fine.sea_ice[i] = if coarse_ocean {
                coarse.sea_ice[ki]
            } else if t_new < fine.salt.freezing(i) {
                1.0
            } else {
                0.0
            };
            fine.temperature[i] = if fine.sea_ice[i] >= fine.params.ice_cover_thickness {
                t_new.min(FREEZING_FRESH)
            } else {
                t_new.max(fine.salt.freezing(i))
            };
        } else {
            if !coarse_ocean {
                fine.glaciers.copy_from(i, &coarse.glaciers, ki);
                fine.thirst[i] = coarse.thirst[ki];
            }
        }
        fine.wind[i] = coarse.wind[ki];
        fine.cloud[i] = coarse.cloud[ki];
        fine.precipitation[i] = coarse.precipitation[ki];
        // Life looks at these before the first step.
        fine.evaporation[i] = coarse.evaporation[ki];
        fine.insolation[i] = coarse.insolation[ki];
        fine.albedo[i] = coarse.albedo[ki];
    }
    fine.land.copy_from(&coarse.land, |i| {
        let k = owner[i];
        (!terrain.is_ocean(i as CellId) && !coarse_terrain.is_ocean(k)).then_some(k as usize)
    });
    fine.land.fill_lakes(&fine.geo, terrain, &fine.drainage);
    fine.stir_lakes(planet, terrain, 0.0);
    fine.salt.copy_from(&coarse.salt, |i| {
        let k = owner[i];
        (terrain.is_ocean(i as CellId) == coarse_terrain.is_ocean(k)).then_some(k as usize)
    });
    fine.move_salt(planet, terrain, LAKE_AGE * GEOLOGIC_YEAR);
    // Carry the last simulated year over too, so yearly statistics and
    // climate zones are available from the start.
    if let Some(year) = &coarse.stats.last_year {
        let temperature: Vec<[f32; 12]> = grid
            .cells()
            .map(|c| {
                let k = owner[c as usize];
                let dh = land_height(terrain, c) - land_height(&coarse_terrain, k);
                year.temperature[k as usize].map(|t| t - (lapse * dh) as f32)
            })
            .collect();
        let precipitation: Vec<[f32; 12]> = grid
            .cells()
            .map(|c| year.precipitation[owner[c as usize] as usize])
            .collect();
        let zones = grid
            .cells()
            .map(|c| {
                let i = c as usize;
                stats::classify(&temperature[i], &precipitation[i], terrain.is_ocean(c))
            })
            .collect();
        fine.stats.last_year = Some(YearSummary {
            temperature,
            precipitation,
            zones,
        });
    }
    // The mapped state defines the new water baseline.
    fine.ocean_water = 0.0;
    progress(1.0);
    fine
}

impl Climate {
    /// Rebuilds the physical geometry for a new planet radius. Per-area
    /// quantities (temperature, water columns) are kept.
    pub fn set_radius(&mut self, grid: &GeodesicGrid, terrain: &Terrain, radius: f64) {
        let growth = (radius / self.radius).powi(2);
        self.radius = radius;
        self.geo = Geometry::new(grid, radius);
        self.land
            .resize(grid, &self.geo, terrain, &self.drainage, growth);
        self.salt.resize(growth);
        // Calls for a new map of the tides at the next step.
        self.tides = Tides::default();
    }
}

#[cfg(test)]
mod spin_up_tests {
    use super::*;
    use dirtbox_planet::Preset;

    #[test]
    fn spin_up_lands_near_the_coarse_equilibrium() {
        let planet = Preset::EarthModern.params();
        let grid = GeodesicGrid::new(24);
        let terrain = Terrain::generate(&grid, &planet, 1);
        let mut calls = 0;
        let climate = spin_up(
            &grid,
            &planet,
            &terrain,
            ClimateParams::default(),
            false,
            4.0,
            &mut |_| calls += 1,
        );
        assert!(calls > 1);
        let mean = climate
            .temperature
            .iter()
            .zip(grid.cells())
            .map(|(t, c)| t * grid.area(c))
            .sum::<f64>()
            / (4.0 * std::f64::consts::PI);
        assert!((280.0..295.0).contains(&mean), "{mean}");
        assert!(climate.temperature.iter().all(|t| t.is_finite()));
        let year = climate
            .stats
            .last_year
            .as_ref()
            .expect("year statistics carried over");
        assert_eq!(year.zones.len(), grid.cell_count());
    }
}
