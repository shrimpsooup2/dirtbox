//! Slow work on a background thread, reporting progress to the UI: building
//! new worlds (a tectonic history plus a few years of climate) and jumping
//! ahead in deep time.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use eframe::egui;

use dirtbox_geology::GenerateOptions;
use dirtbox_planet::Preset;
use dirtbox_sim::{Landscape, World, WorldConfig};

/// What the player chose in the New World dialog.
#[derive(Clone, Debug)]
pub struct WorldRecipe {
    pub preset: Preset,
    pub seed: u64,
    pub subdivision: u32,
    /// Planet years of climate spin-up before the world appears.
    pub spin_up_years: u32,
    /// Start with base bacteria at the vents.
    pub with_life: bool,
    /// Grow the landscape by plate tectonics; otherwise it is noise.
    pub tectonic: bool,
    /// Tectonic history before the world appears, Myr.
    pub history: f64,
}

impl Default for WorldRecipe {
    fn default() -> Self {
        let preset = Preset::EarlyEarth;
        Self {
            preset,
            seed: 1,
            subdivision: 32,
            spin_up_years: 6,
            with_life: true,
            tectonic: true,
            history: GenerateOptions::for_planet(&preset.params()).history,
        }
    }
}

impl WorldRecipe {
    /// Starts from another preset, with the history its planet needs.
    pub fn choose(&mut self, preset: Preset) {
        self.preset = preset;
        self.history = GenerateOptions::for_planet(&preset.params()).history;
    }

    pub fn config(&self) -> WorldConfig {
        WorldConfig {
            seed: self.seed,
            grid_subdivision: self.subdivision,
            seed_life: self.with_life,
            landscape: if self.tectonic {
                Landscape::Tectonic(GenerateOptions {
                    history: self.history,
                    ..Default::default()
                })
            } else {
                Landscape::Noise
            },
            ..WorldConfig::from_preset(self.preset)
        }
    }
}

/// What a background thread is doing.
#[derive(Clone, Debug)]
pub enum Work {
    Create(WorldRecipe),
    /// Jump ahead this many Myr.
    Jump(f64),
}

pub struct PendingWorld {
    pub work: Work,
    progress: Arc<AtomicU64>,
    result: Receiver<Result<World, String>>,
}

impl PendingWorld {
    pub fn start(recipe: WorldRecipe, repaint: egui::Context) -> Self {
        let config = recipe.config();
        let years = recipe.spin_up_years as f64;
        Self::spawn(Work::Create(recipe), repaint, move |report| {
            World::with_spin_up(config, years, report)
        })
    }

    /// Takes the world `myr` million years ahead.
    pub fn jump(mut world: World, myr: f64, repaint: egui::Context) -> Self {
        Self::spawn(Work::Jump(myr), repaint, move |report| {
            world.jump_geology(myr, report);
            Ok(world)
        })
    }

    fn spawn(
        work: Work,
        repaint: egui::Context,
        run: impl FnOnce(&mut dyn FnMut(f64)) -> Result<World, String> + Send + 'static,
    ) -> Self {
        let progress = Arc::new(AtomicU64::new(0f64.to_bits()));
        let (tx, rx) = channel();
        let p = progress.clone();
        std::thread::spawn(move || {
            let mut report = |f: f64| {
                p.store(f.to_bits(), Ordering::Relaxed);
                repaint.request_repaint();
            };
            let _ = tx.send(run(&mut report));
            repaint.request_repaint();
        });
        Self {
            work,
            progress,
            result: rx,
        }
    }

    pub fn progress(&self) -> f64 {
        f64::from_bits(self.progress.load(Ordering::Relaxed))
    }

    /// The finished world, if ready.
    pub fn poll(&self) -> Option<Result<World, String>> {
        match self.result.try_recv() {
            Ok(r) => Some(r),
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => {
                Some(Err("world generation stopped unexpectedly".into()))
            }
        }
    }
}
