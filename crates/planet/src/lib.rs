//! The planetary system: star, orbit, rotation, body, atmosphere (design §3),
//! the astronomy that turns them into seasons and sunlight, and terrain.

pub mod astronomy;
pub mod drainage;
pub mod moons;
pub mod noise;
pub mod params;
pub mod presets;
pub mod stars;
pub mod terrain;

pub use astronomy::{SunState, daily_mean_insolation, instantaneous_insolation};
pub use drainage::Drainage;
pub use moons::{Moon, Tides};
pub use params::{Atmosphere, Body, Interior, Orbit, PlanetParams, Rotation, Star, TerrainParams};
pub use presets::Preset;
pub use stars::{
    ANOXYGENIC_RED_LIMIT_NM, Arrangement, BANDS, Companion, OXYGENIC_RED_LIMIT_NM, Spectrum,
    band_absorption, band_centre, band_response, pigment_bands, pigment_colour, pigment_response,
};
pub use terrain::{Brush, BrushMode, EARTH_EROSION, Terrain};
