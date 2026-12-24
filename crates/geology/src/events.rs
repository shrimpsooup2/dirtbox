//! Things worth telling the player: plates tearing and joining, flood
//! basalts, great earthquakes.

use dirtbox_grid::{CellId, GeodesicGrid};

use crate::physics::MYR;
use crate::tectonics::Motion;
use crate::{Boundary, Geology, grid_spacing};

/// Events kept.
const MEMORY: usize = 200;
/// Stiffness of crustal rock, Pa.
const RIGIDITY: f64 = 4.0e10;
/// Stress released by a great earthquake, Pa.
const STRESS_DROP: f64 = 3.0e6;
/// Temperature below which faults stick and snap rather than creep, K.
const BRITTLE_LIMIT: f64 = 625.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EventKind {
    /// A plate tore apart. Size: share of the surface that broke away.
    PlateRifted,
    /// A plate buckled and one side began to sink. Size: as above.
    TrenchFormed,
    /// Two plates became one. Size: share of the smaller.
    PlatesJoined,
    /// A plume head reached the surface. Size: lava, km³.
    FloodBasalt,
    /// A great earthquake. Size: moment magnitude.
    Earthquake,
    /// The player set off a supervolcano. Size: magma, km³.
    Supervolcano,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Event {
    pub kind: EventKind,
    /// Geologic time, Myr.
    pub time: f64,
    pub cell: CellId,
    pub size: f64,
    /// For earthquakes: whether the sea floor moved enough to raise a
    /// tsunami.
    pub tsunami: bool,
}

impl Event {
    pub fn describe(&self) -> String {
        match self.kind {
            EventKind::PlateRifted => {
                format!(
                    "A plate rifted apart ({:.0}% of the surface)",
                    self.size * 100.0
                )
            }
            EventKind::TrenchFormed => format!(
                "A plate buckled and began to sink ({:.0}% of the surface)",
                self.size * 100.0
            ),
            EventKind::PlatesJoined => format!(
                "Two plates welded together ({:.0}% of the surface)",
                self.size * 100.0
            ),
            EventKind::FloodBasalt => {
                format!("Flood basalt: {:.1} million km³ of lava", self.size / 1e6)
            }
            EventKind::Earthquake => format!(
                "Magnitude {:.1} earthquake{}",
                self.size,
                if self.tsunami { " and tsunami" } else { "" }
            ),
            EventKind::Supervolcano => {
                format!("Supervolcano: {:.0} km³ of magma", self.size)
            }
        }
    }
}

impl Geology {
    pub(crate) fn log(&mut self, kind: EventKind, cell: CellId, size: f64) {
        self.record(Event {
            kind,
            time: self.time,
            cell,
            size,
            tsunami: false,
        });
    }

    fn record(&mut self, event: Event) {
        self.events.push_back(event);
        while self.events.len() > MEMORY {
            self.events.pop_front();
        }
    }

    /// Slip builds up along stuck plate boundaries. Where it reaches what
    /// the fault can hold, a great earthquake lets it go. Its size follows
    /// from the area that breaks: the cold, brittle part of the fault.
    pub(crate) fn accumulate_strain(&mut self, grid: &GeodesicGrid, motion: &Motion, dt: f64) {
        let n = grid.cell_count();
        let spacing = grid_spacing(grid) * self.physics.radius;
        let mut slip = vec![0.0; n];
        let mut length = vec![0.0; n];
        for e in &motion.edges {
            let s = e.slip.length() * dt * MYR;
            for c in [e.cells.0, e.cells.1] {
                slip[c as usize] += s * e.length;
                length[c as usize] += e.length;
            }
        }
        let mut largest: Option<(f64, CellId, bool)> = None;
        for c in grid.cells() {
            let i = c as usize;
            if length[i] <= 0.0 {
                self.map.strain[i] *= (-dt / 0.01).exp();
                continue;
            }
            let (coupling, dip) = match self.map.boundary[i] {
                Boundary::Trench | Boundary::Overriding => (0.6, 15f64),
                Boundary::Collision => (0.6, 15.0),
                Boundary::Transform => (0.8, 90.0),
                _ => (0.2, 60.0),
            };
            let Some(p) = self.parcel_at(c) else {
                continue;
            };
            let span = self.mantle.temperature - self.physics.surface_temperature;
            let cold = p.lid * (BRITTLE_LIMIT - self.physics.surface_temperature) / span;
            let width = cold.min(45e3) / dip.to_radians().sin();
            // A rupture can run about ten times its width along the fault.
            let run = spacing.min(10.0 * width).max(width);
            let holds = STRESS_DROP * width / RIGIDITY;
            self.map.strain[i] += slip[i] / length[i] * coupling;
            if self.map.strain[i] >= holds {
                self.map.strain[i] %= holds;
                let moment = RIGIDITY * width * run * holds;
                let magnitude = (moment.log10() - 9.05) / 1.5;
                let under_water = self.dry[i] < self.sea;
                let thrust = dip < 45.0;
                if largest.is_none_or(|l| magnitude > l.0) {
                    largest = Some((magnitude, c, under_water && thrust && magnitude > 7.8));
                }
            }
        }
        // Long steps span many earthquakes; note the greatest.
        if let Some((magnitude, cell, tsunami)) = largest
            && magnitude >= 8.0
            && self.quakes_logged
        {
            self.record(Event {
                kind: EventKind::Earthquake,
                time: self.time,
                cell,
                size: magnitude,
                tsunami,
            });
        }
    }
}
