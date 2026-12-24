//! Multicellular life (design §6.2, §7). Phase 3 brings producers: plants,
//! mosses and seaweeds as cohorts in every cell, descended from colonies of
//! photosynthetic microbes. Phase 4 brings animals: motile bodies with real
//! physiology. Brains follow in Phase 5.

pub mod animal;
pub mod dead;
mod growth;
pub mod places;
pub mod plant;
pub mod vegetation;
pub mod water;

pub use dead::Dead;
pub use growth::{P_PER_N, SLA};
pub use places::{PLACES, Place, Site};
pub use plant::{FORMS, GrowthForm, KINDS, PlantGenome};
pub use vegetation::{BARE, COHORTS, Cohort, Vegetation, VegetationParams, VegetationStats};
