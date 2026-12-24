//! Motile animals (design §7, Phase 4): bodies built from parts, real
//! physiology on the sim clock, and a population living on the scaled-down
//! living surface (§12.4).

pub mod body;
pub mod brain;
pub mod genome;
pub mod individual;
pub mod population;
mod step;
pub mod surface;
pub mod water;

pub use body::{FoodKind, Medium, Physiology};
pub use genome::{AnimalGenome, PartGene, PartKind};
pub use individual::{Animal, Brood, Conditions, Death, Flows, Ledger};
pub use population::{
    AnimalContext, AnimalParams, AnimalStats, AnimalTotals, Animals, EMPTY_LINEAGE,
};
pub use water::{Around, Posture, WaterLedger, Waterworks};
