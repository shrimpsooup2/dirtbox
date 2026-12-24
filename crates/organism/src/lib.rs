//! Multicellular life (design §6.2, §7). Phase 3 brings producers: plants,
//! mosses and seaweeds as cohorts in every cell, descended from colonies of
//! photosynthetic microbes. Phase 4 brings animals: motile bodies with real
//! physiology. Brains follow in Phase 5.

pub mod animal;
pub mod dead;
pub mod plant;
pub mod vegetation;

pub use dead::Dead;
pub use plant::{GrowthForm, PlantGenome};
pub use vegetation::{
    COHORTS, Cohort, P_PER_N, SLA, Vegetation, VegetationParams, VegetationStats,
};
