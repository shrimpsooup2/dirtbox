//! Plates in motion: forces, drift, trenches, collisions, ridges, break-up
//! and welding.

use std::collections::BTreeMap;

use rayon::prelude::*;

use dirtbox_core::{Rng, Vec3};
use dirtbox_grid::{CellId, GeodesicGrid};
use dirtbox_planet::{PlanetParams, terrain::cells_within};

use crate::events::EventKind;
use crate::physics::{GRANITE_HEAT, MANTLE_DENSITY, MYR, TENSILE_STRENGTH};
use crate::plate::{Mobility, NONE, Plate, Rotation, Slab, TorqueBalance};
use crate::rock::{BASALT, CARBONATE, CARBONATE_PER_MOL, Column, GRANITE, ROCKS, SEDIMENT};
use crate::tools::NUDGE_FORCE;
use crate::{Boundary, Geology, Parcel, corners_around, grid_spacing};

/// How often plates are tested for break-up, Myr.
pub(crate) const SPLIT_CHECK: f64 = 2.0;
/// Places tried per plate and test. The plate tears at the weakest.
const SPLIT_TRIES: usize = 14;
/// Smallest piece that breaks off, as a share of the planet's surface.
const SMALLEST_PIECE: f64 = 0.012;
/// Pieces smaller than this share of the surface are slivers, not plates.
const SLIVER: f64 = 0.002;
/// Thickness of mud on a continent's edge that halves the strength of the
/// old faults there, m.
const MUD_WEAKENING: f64 = 3_000.0;
/// Creep speed that keeps the friction law smooth near zero, m s⁻¹
/// (0.1 cm a year).
const CREEP_SPEED: f64 = 3.2e-11;
/// Plates slower than this against each other are stuck, m s⁻¹ (0.25 cm a
/// year). The crushed, soaked rock of the fault between them stays weak long
/// after it last moved: only after this long, Myr, has it healed. Until then
/// old sutures and fracture zones are where new trenches and rifts start, as
/// on Earth (the Atlantic opened along the scar of an older ocean).
const STUCK_SPEED: f64 = 8.0e-11;
const HEALING_TIME: f64 = 150.0;
/// How hard the mantle flow around a sinking slab draws the plate above it
/// toward the trench, relative to the slab's own pull. The plate can at most
/// keep up with the flow, which moves as fast as the slab would sink freely.
const SUCTION: f64 = 0.45;
/// A plate that is already sinking keeps sinking: starting a new fault costs
/// this much in height of buoyancy, m...
const FAULT_MEMORY: f64 = 1_500.0;
/// ...for this long after the last piece went down, Myr.
const MEMORY_TIME: f64 = 20.0;
/// Speed at which a slab sinks on its own once its plate has stopped, m s⁻¹
/// (3 cm a year).
const FREE_SINK: f64 = 9.5e-10;
/// Share of a slab's cold that the upper mantle takes up while it sinks
/// through (warming it right through takes ~60 Myr; the passage ~15).
const SLAB_CHILL: f64 = 0.35;
/// Horizontal distance from trench to volcanic arc, m.
const ARC_DISTANCE: f64 = 200e3;
/// Magma made per kg of wet basalt that sinks: water driven off the slab
/// melts the mantle above it.
const ARC_MELT: f64 = 0.10;
/// Share of sunken sediment that melts back up.
const SEDIMENT_MELT: f64 = 0.3;
/// Time magma takes to rise and set, Myr.
const MAGMA_TIME: f64 = 3.0;
/// Shares of each rock scraped off a sinking ocean plate onto the other
/// plate. Granite is too light to go down.
const SCRAPED: [f64; ROCKS] = [1.0, 0.03, 0.5, 0.4];
/// The same when a continent is dragged into a trench: half of its lower
/// crust stays behind too.
const STACKED: [f64; ROCKS] = [1.0, 0.5, 1.0, 1.0];
/// How much of a slab's weight a continent's own light mantle root cancels.
const ROOT_BUOYANCY: f64 = 0.7;
/// Share of the slab's weight that the bent plate carries at the trench.
const TRENCH_LOAD: f64 = 0.1;
/// Heat given up by a kg of magma setting in the crust, J.
const MAGMA_HEAT: f64 = 1.2e6;
/// Carbon in magma, mol per kg: ridges, arcs, plumes.
const RIDGE_CARBON: f64 = 0.04;
pub(crate) const ARC_CARBON: f64 = 0.15;
const PLUME_CARBON: f64 = 0.13;
/// Mean height of a cell full of volcanoes that magma can still reach, per
/// metre of lithosphere it rises through. Melt is ~11% lighter than the rock
/// around it, so summits can stand 0.12 L above the mantle's free surface;
/// a volcano's mean height is ~40% of its summit's.
const MAGMA_HEAD: f64 = 0.12 * 0.4;
/// Viscosity of hot, flowing lower crust, Pa s.
const CRUST_VISCOSITY: f64 = 1.0e19;
/// Longest step for that flow, Myr.
const CREEP_STEP: f64 = 0.25;
/// Time dense eclogite takes to drip off the base of the crust, Myr.
const DRIP_TIME: f64 = 10.0;
/// Sediment deeper than this is cooked into granite and gneiss, m, over
/// this many Myr.
const METAMORPHIC_DEPTH: f64 = 8_000.0;
const METAMORPHIC_TIME: f64 = 30.0;
/// Radius a middling plume head spreads its flood basalt over, m.
const HEAD_RADIUS: f64 = 550e3;
/// Time a plume head takes to erupt, Myr.
const HEAD_TIME: f64 = 0.5;

/// A stretch of plate boundary between two neighbouring world cells.
#[derive(Clone, Debug)]
pub(crate) struct Edge {
    pub cells: (CellId, CellId),
    pub parcels: (u32, u32),
    pub plates: (usize, usize),
    pub ids: (u32, u32),
    /// Midpoint, and direction across this cell edge from the first plate to
    /// the second.
    pub x: Vec3,
    pub n: Vec3,
    /// Direction across the fault as a whole. Cell edges zigzag along it; the
    /// fault itself does not.
    pub facing: Vec3,
    /// Length of the cell edge, and of the fault it stands for, m.
    pub length: f64,
    pub span: f64,
    /// Force per metre to slide the fault, N m⁻¹.
    pub strength: f64,
    /// Gravitational push across the boundary, N m⁻¹.
    pub push: f64,
    /// Velocity of the first plate relative to the second, m s⁻¹.
    pub slip: Vec3,
}

/// The solved balance of forces for one step.
pub(crate) struct Motion {
    pub edges: Vec<Edge>,
    /// Gravitational push of each parcel's column, N m⁻¹.
    push: Vec<f64>,
    /// Torque of all forces but drag on each parcel, N m.
    torque: Vec<Vec3>,
    /// Drag on each parcel, N m per rad s⁻¹.
    drag: Vec<Mobility>,
}

/// The slabs hanging from one parcel, taken together.
struct Hanging {
    /// Axis the pull turns the plate about, x × direction.
    axis: Vec3,
    /// Weight, N, and resistance of the mantle, N per m s⁻¹.
    weight: f64,
    drag: f64,
    /// Most the plate's edge can bear, N.
    holds: f64,
    /// Weight and drag beneath each parcel it dives under.
    under: BTreeMap<u32, (f64, f64)>,
}

/// Finds which way each fault faces from the cell edges around it. Along a
/// zigzag the sum of (direction × length) is that of the straight line it
/// follows, so averaging over the neighbourhood recovers the line.
fn straighten(grid: &GeodesicGrid, edges: &mut [Edge]) {
    let mut at: Vec<Vec<u32>> = vec![Vec::new(); grid.cell_count()];
    for (i, e) in edges.iter().enumerate() {
        at[e.cells.0 as usize].push(i as u32);
        at[e.cells.1 as usize].push(i as u32);
    }
    let faced: Vec<(Vec3, f64)> = edges
        .par_iter()
        .map(|e| {
            let mut sum = Vec3::ZERO;
            for c in [e.cells.0, e.cells.1] {
                for &near in std::iter::once(&c).chain(grid.neighbours(c)) {
                    for &i in &at[near as usize] {
                        let o = &edges[i as usize];
                        if o.plates == e.plates {
                            sum += o.n * o.length;
                        } else if (o.plates.1, o.plates.0) == e.plates {
                            sum += o.n * -o.length;
                        }
                    }
                }
            }
            let flat = sum - e.x * sum.dot(e.x);
            if flat.length() < 0.2 * e.length {
                return (e.n, e.length);
            }
            let facing = flat.normalized();
            (facing, e.length * facing.dot(e.n).max(0.0))
        })
        .collect();
    for (e, (facing, span)) in edges.iter_mut().zip(faced) {
        e.facing = facing;
        e.span = span;
    }
}

impl Geology {
    fn world_position(&self, grid: &GeodesicGrid, a: usize) -> Vec3 {
        let p = &self.parcels[a];
        self.plates[p.plate as usize]
            .rotation
            .apply(grid.position(p.cell))
    }

    /// Whether crust next to this frame cell went down a trench recently.
    fn sinking_beside(&self, grid: &GeodesicGrid, plate: &Plate, cell: CellId) -> bool {
        let since = (self.time - MEMORY_TIME) as f32;
        grid.neighbours(cell)
            .iter()
            .any(|&n| plate.raster[n as usize] == NONE && plate.sank[n as usize] > since)
    }

    /// How strongly a parcel resists sinking, m of buoyancy.
    fn float(&self, grid: &GeodesicGrid, a: usize) -> f64 {
        let p = &self.parcels[a];
        let memory = if self.sinking_beside(grid, &self.plates[p.plate as usize], p.cell) {
            FAULT_MEMORY
        } else {
            0.0
        };
        self.physics
            .dry_height(&p.column, p.lid, self.mantle.temperature)
            - memory
    }

    /// Balances the forces on every plate and sets their spins.
    pub(crate) fn solve_motion(&mut self, grid: &GeodesicGrid) -> Motion {
        let radius = self.physics.radius;
        let r2 = radius * radius;
        let temperature = self.mantle.temperature;
        let n = self.parcels.len();

        // Per parcel: gravitational push of its column, drag beneath it, and
        // the torque of the mantle flowing past.
        let columns: Vec<(f64, Mobility, Vec3)> = (0..n)
            .into_par_iter()
            .map(|a| {
                let p = &self.parcels[a];
                let dry = self.parcel_height(a);
                let height = self.physics.wet_height(dry, self.sea);
                let lift = self
                    .mantle
                    .lift(self.mantle.warmth[self.view.home[a] as usize]);
                let push = self
                    .physics
                    .push(&p.column, p.lid, height, self.sea, lift, temperature);
                let c = self.physics.basal_drag(p.lid, temperature) * grid.area(p.cell) * r2;
                let x = self.world_position(grid, a);
                let spread = grid.area(p.cell) / std::f64::consts::TAU;
                let flow = self.mantle.deep.flow[self.view.home[a] as usize];
                let carried = x.cross(flow) * (c * radius);
                (push, Mobility::patch(x, c * r2, spread), carried)
            })
            .collect();
        let mut drag: Vec<Mobility> = columns.iter().map(|c| c.1).collect();
        let mut torque: Vec<Vec3> = columns.iter().map(|c| c.2).collect();

        // Plate boundaries.
        let mut edges = Vec::new();
        for c in grid.cells() {
            let i = c as usize;
            let (a, p) = (self.map.parcel[i], self.map.plate[i]);
            for (k, &nb) in grid.neighbour_range(c).zip(grid.neighbours(c)) {
                let j = nb as usize;
                let (b, q) = (self.map.parcel[j], self.map.plate[j]);
                if nb <= c || p == q || p == NONE || q == NONE {
                    continue;
                }
                let (xc, xn) = (grid.position(c), grid.position(nb));
                let x = (xc + xn).normalized();
                let across = xn - xc;
                let n = (across - x * across.dot(x)).normalized();
                let lid = self.parcels[a as usize]
                    .lid
                    .min(self.parcels[b as usize].lid);
                edges.push(Edge {
                    cells: (c, nb),
                    parcels: (a, b),
                    plates: (p as usize, q as usize),
                    ids: (self.plates[p as usize].id, self.plates[q as usize].id),
                    x,
                    n,
                    facing: n,
                    length: grid.edge_lengths()[k] * radius,
                    span: 0.0,
                    strength: self.physics.strength(lid),
                    push: 0.5 * (columns[a as usize].0 + columns[b as usize].0),
                    slip: Vec3::ZERO,
                });
            }
        }
        straighten(grid, &mut edges);
        for e in &edges {
            let t = e.x.cross(e.n) * (e.push * e.length * radius);
            torque[e.parcels.0 as usize] += -t;
            torque[e.parcels.1 as usize] += t;
        }

        // Slabs pull their plates and are held back by the mantle. Those
        // hanging from the same parcel act together.
        let slab_drag = self.physics.slab_drag(temperature) / self.physics.slab_reach();
        let width = grid_spacing(grid) * radius;
        let mut hung: BTreeMap<u32, Hanging> = Default::default();
        for plate in &self.plates {
            for s in &plate.slabs {
                let Some(a) = self.anchor(grid, plate, s) else {
                    continue;
                };
                let x = plate.rotation.apply(s.position);
                let d = plate.rotation.apply(s.direction);
                let h = hung.entry(a).or_insert(Hanging {
                    axis: Vec3::ZERO,
                    weight: 0.0,
                    drag: 0.0,
                    holds: self.physics.intact_strength(self.parcels[a as usize].lid)
                        * TENSILE_STRENGTH
                        * width,
                    under: BTreeMap::new(),
                });
                h.axis += x.cross(d) * s.weight;
                h.weight += s.weight;
                h.drag += slab_drag * s.area;
                if let Some(b) = self.above(grid, x, d, s.under) {
                    let u = h.under.entry(b).or_default();
                    u.0 += s.weight;
                    u.1 += slab_drag * s.area;
                }
            }
        }
        let hung: Vec<(usize, Hanging)> = hung
            .into_iter()
            .map(|(a, mut h)| {
                h.axis = h.axis * (1.0 / h.weight.max(1.0));
                (a as usize, h)
            })
            .collect();
        // How hard a slab pulls at a given speed, and its drag. It can pull
        // no harder than the plate at the trench can bear: beyond that it
        // stretches and sinks ahead of its plate.
        let slab_pull = |h: &Hanging, spin: Vec3| -> (f64, f64) {
            let speed = spin.dot(h.axis) * radius;
            if h.weight - h.drag * speed > h.holds {
                (h.holds, 0.0)
            } else {
                (h.weight, h.drag)
            }
        };
        let nudges: Vec<Vec3> = self
            .plates
            .iter()
            .map(|p| {
                if p.nudge_until > self.time {
                    p.nudge
                } else {
                    Vec3::ZERO
                }
            })
            .collect();

        // Fault friction depends on the sliding speed it allows, so iterate.
        let count = self.plates.len();
        let mut fixed = nudges.clone();
        let mut held = vec![Mobility::default(); count];
        for (a, p) in self.parcels.iter().enumerate() {
            fixed[p.plate as usize] += torque[a];
            held[p.plate as usize].add(&drag[a]);
        }
        // The player's nudge pulls like a strong slab, so the mantle holds it
        // back like one: the plate moves no faster than such a slab sinks.
        for (p, nudge) in nudges.iter().enumerate() {
            let pull = nudge.length();
            if pull > 0.0 {
                let width = pull / (NUDGE_FORCE * radius);
                let drag = self.physics.slab_drag(temperature) * width * r2;
                held[p].add(&Mobility::axial(*nudge * (1.0 / pull), drag));
            }
        }
        let mut spin: Vec<Vec3> = self.plates.iter().map(|p| p.spin * (1.0 / MYR)).collect();
        let friction = |e: &Edge, spin: &[Vec3]| {
            let slip = (spin[e.plates.0] - spin[e.plates.1]).cross(e.x) * radius;
            // Pulling apart is easier than pushing together.
            let factor = if slip.dot(e.facing) < 0.0 {
                TENSILE_STRENGTH
            } else {
                1.0
            };
            (
                slip,
                factor * e.strength * e.span / (slip.length() + CREEP_SPEED),
            )
        };
        for _ in 0..16 {
            let mut balance = TorqueBalance::new(count);
            for p in 0..count {
                balance.add_resistance(p, p, &held[p], 1.0);
                balance.add_torque(p, fixed[p]);
            }
            for (a, h) in &hung {
                let p = self.parcels[*a].plate as usize;
                let (pull, drag) = slab_pull(h, spin[p]);
                balance.add_torque(p, h.axis * (pull * radius));
                balance.add_resistance(p, p, &Mobility::axial(h.axis, drag * r2), 1.0);
                // The flow a slab drives draws the plate above it in.
                for (&b, &(weight, drag)) in &h.under {
                    let q = self.parcels[b as usize].plate as usize;
                    balance.add_torque(q, h.axis * (-SUCTION * weight * radius));
                    let m = Mobility::axial(h.axis, SUCTION * drag * r2);
                    balance.add_resistance(q, q, &m, 1.0);
                }
            }
            for e in &edges {
                let (_, c) = friction(e, &spin);
                let spread = (e.length / radius).powi(2) / 12.0;
                let m = Mobility::patch(e.x, c * r2, spread);
                let (p, q) = e.plates;
                balance.add_resistance(p, p, &m, 1.0);
                balance.add_resistance(q, q, &m, 1.0);
                balance.add_resistance(p, q, &m, -1.0);
                balance.add_resistance(q, p, &m, -1.0);
            }
            let next = balance.solve();
            // Settled once no plate changes by more than a thousandth.
            let mut settled = true;
            for (s, n) in spin.iter_mut().zip(next) {
                settled &= (n - *s).length() <= 1e-3 * n.length();
                *s = (*s + n) * 0.5;
            }
            if settled {
                break;
            }
        }
        for (a, h) in &hung {
            let p = self.parcels[*a].plate as usize;
            let (pull, held) = slab_pull(h, spin[p]);
            torque[*a] += h.axis * (pull * radius);
            drag[*a].add(&Mobility::axial(h.axis, held * r2));
            for (&b, &(weight, held)) in &h.under {
                torque[b as usize] += h.axis * (-SUCTION * weight * radius);
                drag[b as usize].add(&Mobility::axial(h.axis, SUCTION * held * r2));
            }
        }
        for e in &mut edges {
            let (slip, c) = friction(e, &spin);
            e.slip = slip;
            let t = e.x.cross(slip) * (c * radius);
            torque[e.parcels.0 as usize] += -t;
            torque[e.parcels.1 as usize] += t;
        }
        for (p, w) in self.plates.iter_mut().zip(&spin) {
            p.spin = *w * MYR;
        }
        self.classify(grid, &edges);
        Motion {
            edges,
            push: columns.iter().map(|c| c.0).collect(),
            torque,
            drag,
        }
    }

    /// The parcel of plate `id` that a slab dives under: at `x`, where it
    /// went down, or a little further along its way `d`.
    fn above(&self, grid: &GeodesicGrid, x: Vec3, d: Vec3, id: u32) -> Option<u32> {
        let step = grid_spacing(grid);
        let mut x = x;
        let mut cell = grid.locate(x);
        for _ in 0..4 {
            let a = self.map.parcel[cell as usize];
            if a != NONE && self.plates[self.parcels[a as usize].plate as usize].id == id {
                return Some(a);
            }
            let on = d - x * d.dot(x);
            x = (x + on * step).normalized();
            cell = grid.locate_from(cell, x);
        }
        None
    }

    /// The parcel a slab hangs from: the nearest one back from where it sank.
    fn anchor(&self, grid: &GeodesicGrid, plate: &Plate, s: &Slab) -> Option<u32> {
        let step = grid_spacing(grid);
        let mut x = s.position;
        let mut cell = grid.locate(x);
        for _ in 0..10 {
            if let Some(a) = plate.parcel_at(cell) {
                return Some(a);
            }
            let back = s.direction - x * s.direction.dot(x);
            x = (x - back * step).normalized();
            cell = grid.locate_from(cell, x);
        }
        None
    }

    /// Names what happens at each cell along a plate boundary.
    fn classify(&mut self, grid: &GeodesicGrid, edges: &[Edge]) {
        const M_PER_YEAR: f64 = MYR * 1e-6;
        let n = grid.cell_count();
        // Closing speed, sliding speed and length, summed per cell.
        let mut sums = vec![[0.0; 3]; n];
        let mut other = vec![NONE; n];
        for e in edges {
            let closing = e.slip.dot(e.facing);
            let sliding = (e.slip - e.facing * closing).length();
            for (c, o) in [(e.cells.0, e.parcels.1), (e.cells.1, e.parcels.0)] {
                let s = &mut sums[c as usize];
                s[0] += closing * e.span;
                s[1] += sliding * e.span;
                s[2] += e.span;
                other[c as usize] = other[c as usize].min(o);
            }
        }
        for i in 0..n {
            let [closing, sliding, length] = sums[i];
            let (kind, speed) = if length <= 0.0 {
                (Boundary::None, 0.0)
            } else {
                let (closing, sliding) = (closing / length, sliding / length);
                if closing.hypot(sliding) < CREEP_SPEED {
                    (Boundary::None, 0.0)
                } else if closing.abs() < 0.4 * sliding {
                    (Boundary::Transform, sliding)
                } else if closing < 0.0 {
                    (Boundary::Divergent, -closing)
                } else {
                    let (a, b) = (self.map.parcel[i] as usize, other[i] as usize);
                    let both = self.parcels[a].column.is_continental()
                        && self.parcels[b].column.is_continental();
                    let kind = if both {
                        Boundary::Collision
                    } else if self.float(grid, a) < self.float(grid, b) {
                        Boundary::Trench
                    } else {
                        Boundary::Overriding
                    };
                    (kind, closing)
                }
            };
            self.map.boundary[i] = kind;
            self.map.boundary_speed[i] = speed * M_PER_YEAR;
        }
    }

    /// Turns every plate by its spin and lets slabs sink, chilling the mantle
    /// they pass through.
    pub(crate) fn move_plates(&mut self, grid: &GeodesicGrid, dt: f64) {
        let radius = self.physics.radius;
        let reach = self.physics.slab_reach();
        self.chill.iter_mut().for_each(|c| *c = 0.0);
        for p in &mut self.plates {
            for s in &mut p.slabs {
                let x = p.rotation.apply(s.position);
                let d = p.rotation.apply(s.direction);
                let speed = p.spin.cross(x).dot(d) * radius / MYR;
                let way = speed.max(FREE_SINK) * dt * MYR;
                s.depth += way;
                self.chill[grid.locate(x) as usize] +=
                    SLAB_CHILL * self.physics.slab_cold(s.weight) * (way / reach).min(1.0);
            }
            // Below its reach the slab lets go of its plate and sinks on
            // through the lower mantle.
            for s in p.slabs.iter().filter(|s| s.depth >= reach) {
                self.mantle.deep.add(p.rotation.apply(s.position), s.weight);
            }
            p.slabs.retain(|s| s.depth < reach);
            p.rotation = p.rotation.then(Rotation::from_vector(p.spin * dt));
        }
        let physics = &self.physics;
        let temperature = self.mantle.temperature;
        self.mantle.deep.sink(physics, temperature, dt);
    }

    /// Whether another plate reaches a world point, and the highest-floating
    /// parcel of one that wholly covers it. A plate covers a point wholly
    /// when all three of its cells around the point are filled, and reaches
    /// it when any is. Between the two the point lies on the boundary itself,
    /// whose zigzag is finer than the grid can tell: plates sliding past each
    /// other must neither lose crust there nor make any.
    fn covering(&self, grid: &GeodesicGrid, x: Vec3, not: usize) -> (bool, Option<u32>) {
        let mut reached = false;
        let mut best: Option<(f64, u32)> = None;
        for (q, plate) in self.plates.iter().enumerate() {
            if q == not {
                continue;
            }
            let y = plate.rotation.inverse().apply(x);
            if !plate.may_cover(y) {
                continue;
            }
            let k = grid.locate(y);
            let filled = corners_around(grid, k, y).0.map(|c| plate.parcel_at(c));
            reached |= filled.iter().any(|b| b.is_some());
            if let [Some(b), Some(_), Some(_)] = filled {
                let p = &self.parcels[b as usize];
                let f = self
                    .physics
                    .dry_height(&p.column, p.lid, self.mantle.temperature);
                if best.is_none_or(|t| f > t.0) {
                    best = Some((f, b));
                }
            }
        }
        (reached, best.map(|b| b.1))
    }

    /// The parcel of another plate nearest a world point it reaches, if any:
    /// the one that floats highest.
    fn beside(&self, grid: &GeodesicGrid, x: Vec3, not: usize) -> Option<u32> {
        let mut best: Option<(f64, u32)> = None;
        for (q, plate) in self.plates.iter().enumerate() {
            if q == not {
                continue;
            }
            let y = plate.rotation.inverse().apply(x);
            if !plate.may_cover(y) {
                continue;
            }
            if let Some(b) = plate.parcel_at(grid.locate(y)) {
                let p = &self.parcels[b as usize];
                let f = self
                    .physics
                    .dry_height(&p.column, p.lid, self.mantle.temperature);
                if best.is_none_or(|t| f > t.0) {
                    best = Some((f, b));
                }
            }
        }
        best.map(|b| b.1)
    }

    /// Where plates overlap, the one that floats lower goes under: ocean
    /// floor sinks into the mantle, light rock is scraped off and piles up.
    pub(crate) fn sink_and_collide(&mut self, grid: &GeodesicGrid) {
        let sinking: Vec<Option<u32>> = (0..self.parcels.len())
            .into_par_iter()
            .map(|a| {
                let p = &self.parcels[a];
                let plate = &self.plates[p.plate as usize];
                let edge = grid
                    .neighbours(p.cell)
                    .iter()
                    .any(|&n| plate.raster[n as usize] == NONE);
                if !edge {
                    return None;
                }
                let x = plate.rotation.apply(grid.position(p.cell));
                let b = self.covering(grid, x, p.plate as usize).1?;
                let (fa, fb) = (self.float(grid, a), self.float(grid, b as usize));
                let ids = (
                    plate.id,
                    self.plates[self.parcels[b as usize].plate as usize].id,
                );
                (fa < fb || (fa == fb && ids.0 > ids.1)).then_some(b)
            })
            .collect();
        let gone: Vec<bool> = sinking.iter().map(|s| s.is_some()).collect();
        for (a, b) in sinking.iter().enumerate() {
            if let Some(b) = *b {
                self.sink(grid, a, b as usize, &gone);
            }
        }
        if gone.iter().any(|&g| g) {
            let mut k = 0;
            self.parcels.retain(|_| {
                k += 1;
                !gone[k - 1]
            });
            self.rebuild_rasters();
        }
    }

    /// Parcel `a` goes under parcel `b`.
    fn sink(&mut self, grid: &GeodesicGrid, a: usize, b: usize, gone: &[bool]) {
        let r2 = self.physics.radius * self.physics.radius;
        let parcel = self.parcels[a].clone();
        let (pi, qi) = (parcel.plate as usize, self.parcels[b].plate as usize);
        let area = grid.area(parcel.cell) * r2;
        let x = self.world_position(grid, a);
        let plate = &self.plates[pi];

        // Which way it dives: with the plates' relative motion, unless that
        // points back into its own plate.
        let inland: Vec3 = grid
            .neighbours(parcel.cell)
            .iter()
            .filter(|&&n| plate.raster[n as usize] != NONE)
            .fold(Vec3::ZERO, |s, &n| {
                s + (grid.position(n) - grid.position(parcel.cell))
            });
        let outward = plate.rotation.apply(-inland);
        let outward = outward - x * outward.dot(x);
        let relative = (plate.spin - self.plates[qi].spin).cross(x);
        let mut dive = if relative.dot(outward) > 0.0 {
            relative
        } else {
            outward
        };
        if dive.length() < 1e-12 {
            let y = self.world_position(grid, b);
            dive = y - x * y.dot(x);
        }
        let dive = if dive.length() > 1e-12 {
            dive.normalized()
        } else {
            dirtbox_grid::east_north_at(x).0
        };

        let continental = parcel.column.is_continental();
        let keep = if continental { STACKED } else { SCRAPED };
        let mut scraped = Column::default();
        let mut sunk = Column::default();
        for r in 0..ROCKS {
            scraped.0[r] = parcel.column.0[r] * keep[r];
            sunk.0[r] = parcel.column.0[r] - scraped.0[r];
        }

        // What is scraped off thickens the edges of both plates. A colliding
        // continent crumples over a wider belt.
        let mut belt: Vec<(usize, f64)> = Vec::new();
        let alive = |i: u32| i != NONE && !gone[i as usize];
        let ring = |plate: &Plate, cell: CellId| -> Vec<usize> {
            grid.neighbours(cell)
                .iter()
                .map(|&n| plate.raster[n as usize])
                .filter(|&i| alive(i))
                .map(|i| i as usize)
                .collect()
        };
        let upper = ring(&self.plates[qi], self.parcels[b].cell);
        let lower = ring(&self.plates[pi], parcel.cell);
        let (own, upper_share, lower_share) = if continental {
            (0.3, 0.35, 0.35)
        } else {
            (0.7, 0.3, 0.0)
        };
        if !gone[b] {
            belt.push((b, own));
        }
        for (cells, share) in [(&upper, upper_share), (&lower, lower_share)] {
            for &i in cells {
                belt.push((i, share / cells.len() as f64));
            }
        }
        let total: f64 = belt.iter().map(|b| b.1).sum();
        if total > 0.0 {
            for (i, share) in belt {
                let f = share / total * area / (grid.area(self.parcels[i].cell) * r2);
                self.parcels[i].column.add(&scraped, f);
            }
        } else {
            sunk.add(&scraped, 1.0); // nothing left to scrape it onto
        }

        // The rest sinks. Wet basalt and mud melt some of it back up under
        // the arc; limestone gives half its carbon to the arc's volcanoes.
        let wet = self.wetness();
        let melt = ARC_MELT * wet * sunk.0[BASALT] + SEDIMENT_MELT * sunk.0[SEDIMENT];
        let carbon = sunk.0[CARBONATE] / CARBONATE_PER_MOL;
        self.mantle.rock += (sunk.silicate_mass() - melt) * area;
        self.mantle.carbon += carbon * area;
        let arc = Rotation::from_vector(x.cross(dive) * (ARC_DISTANCE / self.physics.radius));
        let above = {
            let plate = &self.plates[qi];
            let y = plate.rotation.inverse().apply(arc.apply(x));
            plate
                .parcel_at(grid.locate(y))
                .filter(|&i| !gone[i as usize])
                .map(|i| i as usize)
                .or(if gone[b] { None } else { Some(b) })
                .or(upper.first().copied())
                .or(lower.first().copied())
        };
        let rising = melt + parcel.magma;
        match above {
            Some(i) => {
                let f = area / (grid.area(self.parcels[i].cell) * r2);
                self.parcels[i].magma += rising * f;
                self.parcels[i].gas += (0.5 * carbon + parcel.gas) * f;
                self.mantle.carbon -= (0.5 * carbon) * area;
            }
            None => {
                self.mantle.rock += rising * area;
                self.mantle.carbon += parcel.gas * area;
            }
        }

        let root = if continental { ROOT_BUOYANCY } else { 0.0 };
        let weight = self
            .physics
            .slab_weight(parcel.lid, self.mantle.temperature)
            * area
            * (1.0 - root);
        let under = self.plates[qi].id;
        let time = self.time as f32;
        let plate = &mut self.plates[pi];
        let back = plate.rotation.inverse();
        plate.slabs.push(Slab {
            position: back.apply(x),
            direction: back.apply(dive),
            weight,
            area,
            depth: 0.0,
            under,
        });
        plate.sank[parcel.cell as usize] = time;
        plate.raster[parcel.cell as usize] = NONE;
    }

    /// How soaked the rocks are, 0–1 (from the water on the surface).
    pub(crate) fn wetness(&self) -> f64 {
        let layer = self.water / (4.0 * std::f64::consts::PI * self.physics.radius.powi(2));
        layer / (layer + 200.0)
    }

    /// Rebuilds every plate's raster and bounding cap after parcels were
    /// renumbered.
    pub(crate) fn rebuild_rasters(&mut self) {
        for p in &mut self.plates {
            p.raster.iter_mut().for_each(|r| *r = NONE);
        }
        for (a, p) in self.parcels.iter().enumerate() {
            self.plates[p.plate as usize].raster[p.cell as usize] = a as u32;
        }
    }

    fn refresh_caps(&mut self, grid: &GeodesicGrid) {
        let mut sums = vec![Vec3::ZERO; self.plates.len()];
        for p in &mut self.plates {
            p.cells = 0;
            p.area = 0.0;
        }
        for p in &self.parcels {
            sums[p.plate as usize] += grid.position(p.cell);
            let plate = &mut self.plates[p.plate as usize];
            plate.cells += 1;
            plate.area += grid.area(p.cell);
        }
        for (plate, s) in self.plates.iter_mut().zip(&sums) {
            plate.centre = if s.length() > 1e-9 {
                s.normalized()
            } else {
                Vec3::new(0.0, 0.0, 1.0)
            };
            plate.cos_reach = 1.0;
        }
        for p in &self.parcels {
            let plate = &mut self.plates[p.plate as usize];
            plate.cos_reach = plate.cos_reach.min(plate.centre.dot(grid.position(p.cell)));
        }
        let margin = 1.5 * grid_spacing(grid);
        for plate in &mut self.plates {
            let reach = plate.cos_reach.clamp(-1.0, 1.0).acos() + margin;
            plate.cos_reach = if reach >= std::f64::consts::PI {
                -2.0
            } else {
                reach.cos()
            };
        }
    }

    /// Opens new ocean floor wherever plates have parted.
    pub(crate) fn fill_gaps(&mut self, grid: &GeodesicGrid) {
        self.refresh_caps(grid);
        for _ in 0..6 {
            // Empty frame cells beside each plate that no plate covers.
            let mut beside: Vec<(usize, CellId)> = self
                .parcels
                .par_iter()
                .flat_map_iter(|p| {
                    let pi = p.plate as usize;
                    let raster = &self.plates[pi].raster;
                    grid.neighbours(p.cell)
                        .iter()
                        .filter(|&&k| raster[k as usize] == NONE)
                        .map(move |&k| (pi, k))
                })
                .collect();
            beside.sort_unstable();
            beside.dedup();
            let mut open: Vec<(u64, usize, CellId, Vec3)> = beside
                .into_par_iter()
                .filter_map(|(pi, k)| {
                    let plate = &self.plates[pi];
                    let x = plate.rotation.apply(grid.position(k));
                    if self.covering(grid, x, pi).0 {
                        return None;
                    }
                    // Shuffled, so a ridge feeds both its plates.
                    let key = Rng::stream(self.seed, 0x11 + plate.id as u64, k as u64, self.tick)
                        .next_u64();
                    Some((key, pi, k, x))
                })
                .collect();
            if open.is_empty() {
                break;
            }
            open.sort_by_key(|o| (o.0, o.1, o.2));
            for (_, pi, k, x) in open {
                // An earlier claim this pass may have covered it.
                if self.covering(grid, x, pi).0 {
                    continue;
                }
                self.well_up(grid, pi, k, x);
            }
        }
    }

    /// New ocean crust from melting mantle at a ridge.
    fn well_up(&mut self, grid: &GeodesicGrid, pi: usize, k: CellId, x: Vec3) {
        let area = grid.area(k) * self.physics.radius.powi(2);
        let warmth = self.mantle.warmth[grid.locate(x) as usize];
        let crust = self.physics.ridge_crust(self.mantle.temperature + warmth);
        let column = Column::from_thickness([0.0, crust, 0.0, 0.0]);
        let lid = self
            .physics
            .cool_lid(4_000.0, self.mantle.temperature, 0.0, 0.5 * MYR);
        self.mantle.rock -= column.mass() * area;
        let a = self.parcels.len() as u32;
        self.parcels.push(Parcel {
            plate: pi as u32,
            cell: k,
            column,
            lid,
            formed: self.time,
            magma: 0.0,
            gas: 0.0,
        });
        let plate = &mut self.plates[pi];
        plate.raster[k as usize] = a;
        plate.cos_reach = plate
            .cos_reach
            .min(plate.centre.dot(grid.position(k)) - 2.0 * grid_spacing(grid));
    }

    /// Pieces cut off from their plate become plates of their own, and
    /// plates with nothing left disappear.
    pub(crate) fn settle_plates(&mut self, grid: &GeodesicGrid) {
        let n = grid.cell_count();
        let mut seen = vec![false; self.parcels.len()];
        let mut fresh: Vec<Plate> = Vec::new();
        let first_new = self.plates.len();
        let mut members: Vec<Vec<usize>> = vec![Vec::new(); first_new];
        for (a, p) in self.parcels.iter().enumerate() {
            members[p.plate as usize].push(a);
        }
        for (pi, own) in members.into_iter().enumerate() {
            let mut pieces: Vec<Vec<u32>> = Vec::new();
            for a in own {
                if seen[a] {
                    continue;
                }
                let mut piece = vec![a as u32];
                seen[a] = true;
                let mut at = 0;
                while at < piece.len() {
                    let cell = self.parcels[piece[at] as usize].cell;
                    for &nb in grid.neighbours(cell) {
                        let b = self.plates[pi].raster[nb as usize];
                        if b != NONE && !seen[b as usize] {
                            seen[b as usize] = true;
                            piece.push(b);
                        }
                    }
                    at += 1;
                }
                pieces.push(piece);
            }
            // The largest piece stays; the rest leave.
            pieces.sort_by_key(|p| (std::cmp::Reverse(p.len()), p[0]));
            for piece in pieces.into_iter().skip(1) {
                let old = &self.plates[pi];
                let mut plate = Plate::new(self.next_plate, n, self.time);
                self.next_plate += 1;
                plate.rotation = old.rotation;
                plate.spin = old.spin;
                plate.sank = old.sank.clone();
                let index = (first_new + fresh.len()) as u32;
                for a in piece {
                    let cell = self.parcels[a as usize].cell;
                    plate.raster[cell as usize] = a;
                    self.plates[pi].raster[cell as usize] = NONE;
                    self.parcels[a as usize].plate = index;
                }
                fresh.push(plate);
            }
        }
        if !fresh.is_empty() {
            self.plates.extend(fresh);
            self.refresh_caps(grid);
            self.share_out_slabs(grid);
            self.dock_slivers(grid, first_new);
        }
        self.drop_empty_plates();
        self.rebuild_rasters();
        self.refresh_caps(grid);
    }

    /// Slivers shaved off a plate have nothing to drive them: each docks onto
    /// the plate it lies against, as terranes do.
    fn dock_slivers(&mut self, grid: &GeodesicGrid, first: usize) {
        for small in first..self.plates.len() {
            if self.plates[small].area > SLIVER * 4.0 * std::f64::consts::PI {
                continue;
            }
            let mut contact = vec![0usize; self.plates.len()];
            for p in &self.parcels {
                if p.plate as usize != small {
                    continue;
                }
                for &nb in grid.neighbours(p.cell) {
                    let x = self.plates[small].rotation.apply(grid.position(nb));
                    if let Some(b) = self.beside(grid, x, small) {
                        contact[self.parcels[b as usize].plate as usize] += 1;
                    }
                }
            }
            let host = (0..contact.len())
                .filter(|&q| contact[q] > 0)
                .max_by_key(|&q| (contact[q], std::cmp::Reverse(q)));
            if let Some(big) = host {
                self.join(grid, small, big);
                self.refresh_caps(grid);
            }
        }
    }

    /// Gives each slab to the piece of its old plate it hangs from.
    fn share_out_slabs(&mut self, grid: &GeodesicGrid) {
        let mut moves = Vec::new();
        for (pi, plate) in self.plates.iter().enumerate() {
            for (si, s) in plate.slabs.iter().enumerate() {
                if self.anchor(grid, plate, s).is_some() {
                    continue;
                }
                let new_home = self.plates.iter().position(|q| {
                    q.id != plate.id
                        && q.rotation == plate.rotation
                        && self.anchor(grid, q, s).is_some()
                });
                moves.push((pi, si, new_home));
            }
        }
        for (pi, si, home) in moves.into_iter().rev() {
            let slab = self.plates[pi].slabs.remove(si);
            if let Some(q) = home {
                self.plates[q].slabs.push(slab);
            }
        }
        // And point slabs at the plate now above them.
        let ids: Vec<u32> = self.plates.iter().map(|p| p.id).collect();
        for pi in 0..self.plates.len() {
            for si in 0..self.plates[pi].slabs.len() {
                let x = self.plates[pi]
                    .rotation
                    .apply(self.plates[pi].slabs[si].position);
                if let Some(b) = self.beside(grid, x, pi) {
                    self.plates[pi].slabs[si].under = ids[self.parcels[b as usize].plate as usize];
                }
            }
        }
    }

    fn drop_empty_plates(&mut self) {
        let mut used = vec![false; self.plates.len()];
        for p in &self.parcels {
            used[p.plate as usize] = true;
        }
        if used.iter().all(|&u| u) {
            return;
        }
        let mut index = vec![NONE; self.plates.len()];
        let mut next = 0;
        for (i, &u) in used.iter().enumerate() {
            if u {
                index[i] = next;
                next += 1;
            }
        }
        for p in &mut self.parcels {
            p.plate = index[p.plate as usize];
        }
        let mut k = 0;
        self.plates.retain(|_| {
            k += 1;
            used[k - 1]
        });
    }

    /// Plates that have stopped moving against each other heal into one.
    pub(crate) fn weld(&mut self, grid: &GeodesicGrid, motion: &Motion, dt: f64) {
        let mut pairs: BTreeMap<(u32, u32), (f64, f64)> = Default::default();
        for e in &motion.edges {
            let key = (e.ids.0.min(e.ids.1), e.ids.0.max(e.ids.1));
            let s = pairs.entry(key).or_default();
            s.0 += e.slip.length() * e.length;
            s.1 += e.length;
        }
        let mut stuck = BTreeMap::new();
        for (key, (speed, length)) in &pairs {
            if speed / length < STUCK_SPEED {
                let t = self.locked.get(key).copied().unwrap_or(0.0) + dt;
                stuck.insert(*key, t);
            }
        }
        self.locked = stuck;
        // Small fragments follow their neighbours sooner: little keeps them
        // moving on their own.
        let sphere = 4.0 * std::f64::consts::PI;
        let ready: Vec<((u32, u32), f64)> = pairs
            .iter()
            .filter_map(|(&(p, q), &(_, length))| {
                let smaller = [p, q]
                    .iter()
                    .filter_map(|&id| self.plates.iter().find(|x| x.id == id))
                    .map(|x| x.area / sphere)
                    .fold(f64::MAX, f64::min);
                let need = HEALING_TIME * (smaller / 0.02).min(1.0);
                let held = self.locked.get(&(p, q)).copied().unwrap_or(0.0);
                let tiny = smaller < SLIVER;
                (tiny || (held > 0.0 && held >= need)).then_some(((p, q), length))
            })
            .collect();
        let mut done: Vec<u32> = Vec::new();
        // Longest boundaries first, so fragments join the plate they touch
        // most.
        let mut ready = ready;
        ready.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        for ((p, q), _) in ready {
            if done.contains(&p) || done.contains(&q) {
                continue;
            }
            let find = |id: u32| self.plates.iter().position(|x| x.id == id);
            let (Some(pi), Some(qi)) = (find(p), find(q)) else {
                continue;
            };
            let (small, big) = if self.plates[pi].area < self.plates[qi].area {
                (pi, qi)
            } else {
                (qi, pi)
            };
            done.push(p);
            done.push(q);
            if self.plates[small].area / sphere > 0.01 {
                let c = grid.locate(self.plates[small].rotation.apply(self.plates[small].centre));
                self.log(EventKind::PlatesJoined, c, self.plates[small].area / sphere);
            }
            self.join(grid, small, big);
        }
        if !done.is_empty() {
            self.drop_empty_plates();
            self.rebuild_rasters();
            self.refresh_caps(grid);
        }
    }

    /// Moves the crust of plate `small` onto plate `big`'s frame. Rock is
    /// conserved: where cells don't line up one to one, columns are shared
    /// or stacked.
    fn join(&mut self, grid: &GeodesicGrid, small: usize, big: usize) {
        let turn = self.plates[small]
            .rotation
            .then(self.plates[big].rotation.inverse());
        let footprint = self.plates[small].raster.clone();
        let back = turn.inverse();
        let inside =
            |cell: CellId| footprint[grid.locate(back.apply(grid.position(cell))) as usize] != NONE;
        let members: Vec<usize> = (0..self.parcels.len())
            .filter(|&a| self.parcels[a].plate as usize == small)
            .collect();
        let mut dead = vec![false; self.parcels.len()];
        let mut homeless = Vec::new();
        let mut touched = Vec::with_capacity(members.len());
        for &a in &members {
            let k = grid.locate(turn.apply(grid.position(self.parcels[a].cell)));
            touched.push(k);
            if self.plates[big].raster[k as usize] == NONE {
                self.place(grid, a, big, k);
            } else {
                homeless.push((a, k));
            }
        }
        for (a, k) in homeless {
            let spot = grid
                .neighbours(k)
                .iter()
                .copied()
                .find(|&n| self.plates[big].raster[n as usize] == NONE && inside(n));
            match spot {
                Some(n) => self.place(grid, a, big, n),
                None => {
                    let b = self.plates[big].raster[k as usize] as usize;
                    let f = grid.area(self.parcels[a].cell) / grid.area(self.parcels[b].cell);
                    let (column, magma, gas) = {
                        let p = &self.parcels[a];
                        (p.column, p.magma, p.gas)
                    };
                    let into = &mut self.parcels[b];
                    into.column.add(&column, f);
                    into.magma += magma * f;
                    into.gas += gas * f;
                    dead[a] = true;
                }
            }
        }
        // Cells inside the old footprint that nothing landed on take a share
        // of their neighbours' rock.
        let mut holes: Vec<CellId> = touched
            .iter()
            .flat_map(|&k| grid.neighbours(k).iter().copied())
            .filter(|&k| self.plates[big].raster[k as usize] == NONE && inside(k))
            .collect();
        holes.sort_unstable();
        holes.dedup();
        for k in holes {
            let givers: Vec<usize> = grid
                .neighbours(k)
                .iter()
                .map(|&n| self.plates[big].raster[n as usize])
                .filter(|&b| b != NONE)
                .map(|b| b as usize)
                .collect();
            let Some(&first) = givers.first() else {
                continue;
            };
            let share = 1.0 / (givers.len() + 1) as f64;
            let mut new = Parcel {
                plate: big as u32,
                cell: k,
                column: Column::default(),
                lid: self.parcels[first].lid,
                formed: self.parcels[first].formed,
                magma: 0.0,
                gas: 0.0,
            };
            for b in givers {
                let f = share * grid.area(self.parcels[b].cell) / grid.area(k);
                let p = &mut self.parcels[b];
                new.column.add(&p.column, f);
                new.magma += p.magma * f;
                new.gas += p.gas * f;
                p.column = p.column.scaled(1.0 - share);
                p.magma *= 1.0 - share;
                p.gas *= 1.0 - share;
            }
            self.plates[big].raster[k as usize] = self.parcels.len() as u32;
            self.parcels.push(new);
            dead.push(false);
        }
        // Slabs keep hanging from the joined plate, unless they lay between
        // the two.
        let (small_id, big_id) = (self.plates[small].id, self.plates[big].id);
        let mut slabs = std::mem::take(&mut self.plates[small].slabs);
        for s in &mut slabs {
            s.position = turn.apply(s.position);
            s.direction = turn.apply(s.direction);
        }
        self.plates[big].slabs.extend(slabs);
        for p in &mut self.plates {
            for s in &mut p.slabs {
                if s.under == small_id {
                    s.under = big_id;
                }
            }
        }
        self.plates[big].slabs.retain(|s| s.under != big_id);
        let recent = (self.time - MEMORY_TIME) as f32;
        for k in grid.cells() {
            let t = self.plates[small].sank[k as usize];
            if t > recent {
                let j = grid.locate(turn.apply(grid.position(k))) as usize;
                let s = &mut self.plates[big].sank[j];
                *s = s.max(t);
            }
        }
        let mut k = 0;
        self.parcels.retain(|_| {
            k += 1;
            !dead[k - 1]
        });
        self.rebuild_rasters();
    }

    /// Puts parcel `a` in an empty cell of a plate, keeping its rock mass.
    fn place(&mut self, grid: &GeodesicGrid, a: usize, plate: usize, k: CellId) {
        let p = &mut self.parcels[a];
        let f = grid.area(p.cell) / grid.area(k);
        p.column = p.column.scaled(f);
        p.magma *= f;
        p.gas *= f;
        p.plate = plate as u32;
        p.cell = k;
        self.plates[plate].raster[k as usize] = a as u32;
    }

    /// Tears a plate in two where the forces on its parts pull apart (a
    /// rift) or press together (a new trench) harder than its lithosphere
    /// can bear.
    pub(crate) fn break_up(&mut self, grid: &GeodesicGrid, motion: &Motion) {
        let sphere = 4.0 * std::f64::consts::PI;
        for pi in 0..self.plates.len() {
            if self.plates[pi].area < 2.2 * SMALLEST_PIECE * sphere {
                continue;
            }
            if let Some((side, tension)) = self.weakest_cut(grid, motion, pi) {
                self.split(grid, pi, &side, tension);
            }
        }
    }

    /// The cut through a plate most overloaded by the forces across it, as
    /// the parcels on one side, if any would fail. Positive tension pulls
    /// apart.
    fn weakest_cut(
        &self,
        grid: &GeodesicGrid,
        motion: &Motion,
        pi: usize,
    ) -> Option<(Vec<u32>, f64)> {
        let plate = &self.plates[pi];
        let radius = self.physics.radius;
        let spin = plate.spin * (1.0 / MYR);
        let members: Vec<u32> = (0..self.parcels.len() as u32)
            .filter(|&a| self.parcels[a as usize].plate as usize == pi)
            .collect();
        let area: f64 = plate.area;
        // What the plate's surroundings push back with: the state of its
        // edges, or, when one plate covers the planet, the mean of its own
        // push, since a closed shell can lean on nothing but itself.
        let (sum, around) = motion
            .edges
            .iter()
            .filter(|e| e.plates.0 == pi || e.plates.1 == pi)
            .fold((0.0, 0.0), |(s, l), e| {
                (s + e.push * e.length, l + e.length)
            });
        let surroundings = if around > 0.0 {
            sum / around
        } else {
            let own = members.iter().map(|&a| {
                let w = grid.area(self.parcels[a as usize].cell);
                (w * motion.push[a as usize], w)
            });
            let (s, w) = own.fold((0.0, 0.0), |(s, t), (p, w)| (s + p, t + w));
            s / w
        };
        let mut rng = Rng::stream(self.seed, 0x5711, plate.id as u64, self.tick);
        let cuts: Vec<(Vec3, Vec3, u8)> = (0..SPLIT_TRIES)
            .map(|k| {
                // A great circle through a random point, bent a little, as
                // real rifts are by older weaknesses.
                let a = members[rng.below(members.len() as u64) as usize];
                let x = grid.position(self.parcels[a as usize].cell);
                let (e, n) = dirtbox_grid::east_north_at(x);
                let t = rng.range_f64(0.0, std::f64::consts::TAU);
                let normal = e * t.cos() + n * t.sin();
                let bend = Vec3::new(rng.normal(), rng.normal(), rng.normal()) * 0.6;
                (normal, bend, (k % 3) as u8)
            })
            .collect();
        let best = cuts
            .into_par_iter()
            .filter_map(|(normal, bend, kind)| {
                let side = |a: u32| {
                    let p = &self.parcels[a as usize];
                    let x = grid.position(p.cell);
                    let wave = 0.12 * (5.0 * x.dot(bend)).sin();
                    let half = normal.dot(x) + wave > 0.0;
                    match kind {
                        0 => half,
                        // Follow the edge of a continent where there is one:
                        // the old rift there is a ready-made weakness.
                        1 => half && !p.column.is_continental(),
                        _ => half || p.column.is_continental(),
                    }
                };
                let mut torque = Vec3::ZERO;
                let mut drag = Mobility::default();
                let mut part = 0.0;
                // Torque of 1 N per metre of tension along the cut, its
                // length and its strength.
                let mut unit = Vec3::ZERO;
                let mut length = 0.0;
                let mut strength = 0.0;
                let mut push = 0.0;
                for &a in &members {
                    if !side(a) {
                        continue;
                    }
                    torque += motion.torque[a as usize];
                    drag.add(&motion.drag[a as usize]);
                    let p = &self.parcels[a as usize];
                    part += grid.area(p.cell);
                    let x = grid.position(p.cell);
                    for (k, &nb) in grid.neighbour_range(p.cell).zip(grid.neighbours(p.cell)) {
                        let b = plate.raster[nb as usize];
                        if b == NONE || side(b) {
                            continue;
                        }
                        let l = grid.edge_lengths()[k] * radius;
                        let across = grid.edge_normals()[k];
                        let axis = plate.rotation.apply(x.cross(across));
                        unit += axis * (l * radius);
                        length += l;
                        let q = &self.parcels[b as usize];
                        let lid = p.lid.min(q.lid);
                        // The edge of a continent is where an older one tore:
                        // its faults are still there, soaked and weak.
                        let old_rift = p.column.is_continental() != q.column.is_continental();
                        push += l * 0.5 * (motion.push[a as usize] + motion.push[b as usize]);
                        strength += l * if old_rift {
                            // Thick wet mud traps water under pressure, which
                            // takes the load off the faults below it.
                            let mud = p
                                .column
                                .thickness_of(SEDIMENT)
                                .max(q.column.thickness_of(SEDIMENT));
                            self.physics.strength(lid) / (1.0 + mud / MUD_WEAKENING)
                        } else {
                            self.physics.intact_strength(lid)
                        };
                    }
                }
                let sphere = 4.0 * std::f64::consts::PI;
                if part < SMALLEST_PIECE * sphere
                    || area - part < SMALLEST_PIECE * sphere
                    || length <= 0.0
                {
                    return None;
                }
                // What the other side must do to this side to keep them
                // moving as one, as a force along the cut. High ground also
                // spreads under its own weight (tension) and low, dense old
                // sea floor is squeezed by its surroundings.
                let held = drag.apply(spin) - torque;
                let pulled = if unit.length() < 0.35 * length * radius {
                    // The cut closes on itself: forces on the piece inside
                    // cannot pull it off in any one direction.
                    -surroundings
                } else {
                    held.dot(unit) / unit.dot(unit)
                };
                let tension = pulled + push / length;
                let strength = strength / length;
                let load = if tension > 0.0 {
                    tension / (TENSILE_STRENGTH * strength)
                } else {
                    -tension / strength
                };
                (load > 1.0).then(|| {
                    let cells: Vec<u32> = members.iter().copied().filter(|&a| side(a)).collect();
                    (load, cells, tension)
                })
            })
            .collect::<Vec<_>>()
            .into_iter()
            .reduce(|a, b| if b.0 > a.0 { b } else { a });
        best.map(|(_, cells, tension)| (cells, tension))
    }

    /// Cuts `side` out of a plate as a new plate.
    pub(crate) fn split(&mut self, grid: &GeodesicGrid, pi: usize, side: &[u32], tension: f64) {
        let old = &self.plates[pi];
        let mut plate = Plate::new(self.next_plate, grid.cell_count(), self.time);
        self.next_plate += 1;
        plate.rotation = old.rotation;
        plate.spin = old.spin;
        plate.sank = old.sank.clone();
        let index = self.plates.len() as u32;
        let mut middle = Vec3::ZERO;
        for &a in side {
            let cell = self.parcels[a as usize].cell;
            plate.raster[cell as usize] = a;
            self.plates[pi].raster[cell as usize] = NONE;
            self.parcels[a as usize].plate = index;
        }
        for &a in side {
            let cell = self.parcels[a as usize].cell;
            for &nb in grid.neighbours(cell) {
                if self.plates[pi].raster[nb as usize] != NONE {
                    middle += grid.position(cell);
                }
            }
        }
        let share = side
            .iter()
            .map(|&a| grid.area(self.parcels[a as usize].cell))
            .sum::<f64>()
            / (4.0 * std::f64::consts::PI);
        let at = if middle.length() > 1e-9 {
            grid.locate(plate.rotation.apply(middle.normalized()))
        } else {
            grid.locate(plate.rotation.apply(plate.centre))
        };
        self.plates.push(plate);
        self.refresh_caps(grid);
        self.share_out_slabs(grid);
        let kind = if tension > 0.0 {
            EventKind::PlateRifted
        } else {
            EventKind::TrenchFormed
        };
        self.log(kind, at, share);
    }

    /// Heat and melt: plates cool, arcs and plumes add rock, deep crust turns
    /// dense and drips away, deep mud cooks into granite.
    pub(crate) fn heat_and_melt(&mut self, grid: &GeodesicGrid, planet: &PlanetParams, dt: f64) {
        let seconds = dt * MYR;
        let r2 = self.physics.radius * self.physics.radius;
        let temperature = self.mantle.temperature;
        let physics = &self.physics;
        let warmth = &self.mantle.warmth;
        let home = &self.view.home;
        let rise = 1.0 - (-dt / MAGMA_TIME).exp();
        let drip = 1.0 - (-dt / DRIP_TIME).exp();
        let cook = 1.0 - (-dt / METAMORPHIC_TIME).exp();
        let eclogite = physics.eclogite_depth();
        // (rock erupted, carbon let out, rock dripped), per m².
        let out: Vec<(f64, f64, f64, f64)> = self
            .parcels
            .par_iter_mut()
            .enumerate()
            .map(|(a, p)| {
                let magma = p.magma * rise;
                let gas = p.gas * rise;
                p.magma -= magma;
                p.gas -= gas;
                p.column.0[GRANITE] += 0.75 * magma;
                p.column.0[BASALT] += 0.25 * magma;
                let w = warmth[home[a] as usize];
                let heat =
                    physics.basal_heat(temperature + w) + magma * MAGMA_HEAT / seconds.max(1.0);
                p.lid = physics.cool_lid(p.lid, temperature, heat, seconds);
                let too_deep = (p.column.thickness() - eclogite).max(0.0);
                let dripped = too_deep.min(p.column.thickness_of(BASALT))
                    * crate::rock::DENSITY[BASALT]
                    * drip;
                p.column.0[BASALT] -= dripped;
                let mud = (p.column.thickness_of(SEDIMENT) - METAMORPHIC_DEPTH).max(0.0)
                    * crate::rock::DENSITY[SEDIMENT]
                    * cook;
                p.column.0[SEDIMENT] -= mud;
                p.column.0[GRANITE] += mud;
                (magma, gas, dripped, magma * ARC_CARBON + gas)
            })
            .collect();
        for (a, (magma, gas, dripped, carbon)) in out.into_iter().enumerate() {
            let area = grid.area(self.parcels[a].cell) * r2;
            let c = self.view.home[a] as usize;
            self.tally.volcanic[c] += magma * area;
            self.tally.arc += magma * area;
            self.tally.carbon[c] += carbon * area;
            // Limestone's carbon passes through the mantle's account on its
            // way out through the volcano.
            self.mantle.carbon += gas * area;
            self.mantle.rock += dripped * area;
        }

        // Plumes.
        let mut rng = Rng::stream(self.seed, 0x9107, 0, self.tick);
        let born = self
            .mantle
            .step_plumes(&self.physics, self.time, dt, &mut rng);
        for id in born {
            let p = self.mantle.plumes.iter().find(|p| p.id == id).unwrap();
            let (c, head) = (grid.locate(p.position), p.head);
            self.log(EventKind::FloodBasalt, c, head / 2_950.0 / 1e9);
        }
        for k in 0..self.mantle.plumes.len() {
            self.erupt_plume(grid, k, dt);
        }

        let lid: Vec<f64> = self
            .map
            .parcel
            .iter()
            .map(|&a| {
                if a == NONE {
                    self.physics.settled_lid(self.mantle.temperature)
                } else {
                    self.parcels[a as usize].lid
                }
            })
            .collect();
        let physics = self.physics.clone();
        self.mantle
            .step(grid, planet, &physics, &lid, &self.chill, dt);
        let span = self.mantle.temperature - self.physics.surface_temperature;
        for (i, &l) in lid.iter().enumerate() {
            let a = self.map.parcel[i];
            let granite = if a == NONE {
                0.0
            } else {
                self.parcels[a as usize].column.thickness_of(GRANITE)
            };
            self.map.heat_flow[i] =
                crate::physics::CONDUCTIVITY * span / l + granite * GRANITE_HEAT;
        }
    }

    /// One plume melts through the lithosphere above it.
    fn erupt_plume(&mut self, grid: &GeodesicGrid, k: usize, dt: f64) {
        let plume = self.mantle.plumes[k].clone();
        let c = grid.locate(plume.position);
        let lid = self
            .parcel_at(c)
            .map_or(self.physics.settled_lid(self.mantle.temperature), |p| p.lid);
        let tail = plume.melt_rate(lid) * dt * MYR;
        // The tail comes up over ~100 km: shared between the cells around it
        // so an island chain grows smoothly as the plate passes.
        let radius = self.physics.radius;
        let reach = (100e3 / radius).max(1.1 * grid_spacing(grid));
        let mut spots: Vec<(CellId, f64)> = cells_within(grid, plume.position, reach)
            .into_iter()
            .map(|c| {
                let d = grid.position(c).dot(plume.position).clamp(-1.0, 1.0).acos();
                (c, (1.0 - (d / reach).powi(2)).max(0.0).powi(3))
            })
            .collect();
        let sum: f64 = spots.iter().map(|s| s.1).sum();
        if sum <= 0.0 {
            spots = vec![(c, 1.0)];
        }
        let sum: f64 = spots.iter().map(|s| s.1).sum();
        for (c, w) in spots {
            self.erupt(grid, c, tail * w / sum);
        }
        // The head floods a region with lava.
        let burst = plume.head * (1.0 - (-dt / HEAD_TIME).exp());
        if burst > 1e10 {
            let spread = HEAD_RADIUS * (plume.head / 3.0e18).cbrt().clamp(0.2, 2.0);
            let cells = cells_within(grid, plume.position, spread / radius);
            let area: f64 = cells.iter().map(|&c| grid.area(c)).sum();
            for c in cells {
                self.erupt(grid, c, burst * grid.area(c) / area);
            }
        }
        self.mantle.plumes[k].head -= burst;
    }

    /// Adds `mass` kg of basalt from the deep mantle at a world cell. Magma
    /// can only rise as high as the weight of the lithosphere around it can
    /// push it: where a volcano has grown to that height, it breaks out on
    /// lower ground nearby.
    pub(crate) fn erupt(&mut self, grid: &GeodesicGrid, c: CellId, mass: f64) {
        let mut c = c;
        for _ in 0..12 {
            let i = c as usize;
            let lid = self.parcel_at(c).map_or(0.0, |p| p.lid);
            if self.dry[i] < MAGMA_HEAD * lid {
                break;
            }
            let lowest = grid
                .neighbours(c)
                .iter()
                .copied()
                .min_by(|&a, &b| {
                    self.dry[a as usize]
                        .total_cmp(&self.dry[b as usize])
                        .then(a.cmp(&b))
                })
                .unwrap();
            if self.dry[lowest as usize] >= self.dry[i] {
                break;
            }
            c = lowest;
        }
        let mut rock = Column::default();
        rock.0[BASALT] = mass;
        self.lay_down(grid, c, &rock);
        self.mantle.rock -= mass;
        self.tally.volcanic[c as usize] += mass;
        self.tally.plume += mass;
        self.tally.carbon[c as usize] += mass * PLUME_CARBON;
    }

    /// Adds rock (kg of each kind) to the crust under a world cell.
    pub(crate) fn lay_down(&mut self, grid: &GeodesicGrid, c: CellId, rock: &Column) {
        let r2 = self.physics.radius * self.physics.radius;
        let area = self.view.home_area[c as usize];
        if area > 0.0 {
            // Every parcel whose centre lies here shares it.
            for a in self.residents(c) {
                self.parcels[a].column.add(rock, 1.0 / area);
            }
        } else {
            let a = self.map.parcel[c as usize];
            if a != NONE {
                let p = &mut self.parcels[a as usize];
                p.column.add(rock, 1.0 / (grid.area(p.cell) * r2));
            }
        }
    }

    /// Parcels on top whose centre lies in a world cell.
    pub(crate) fn residents(&self, c: CellId) -> Vec<usize> {
        let r = &self.view.residents;
        let (start, end) = (r.0[c as usize] as usize, r.0[c as usize + 1] as usize);
        r.1[start..end].iter().map(|&a| a as usize).collect()
    }

    /// Ridges make crust and breathe out CO₂ continuously, though the grid
    /// adds floor a cell at a time.
    pub(crate) fn tally_boundaries(&mut self, motion: &Motion, dt: f64) {
        let crust = self.physics.ridge_crust(self.mantle.temperature) * 2_950.0;
        for e in &motion.edges {
            let closing = e.slip.dot(e.facing);
            if closing > 0.0 {
                self.tally.lost_floor += closing * e.span * dt * MYR;
            } else {
                let area = -closing * e.span * dt * MYR;
                let thin = self.parcels[e.parcels.0 as usize]
                    .lid
                    .min(self.parcels[e.parcels.1 as usize].lid);
                // A continent being stretched melts little until it is thin.
                let melt = (1.0 - thin / 100e3).max(0.0) * crust * area;
                // All the carbon of the rock that melts goes with the first
                // melt. Hotter mantle melts deeper and further, so its
                // thicker crust holds less in each kg (∝ 1/√thickness).
                let dilution = self.physics.ridge_dilution(self.mantle.temperature);
                self.tally.new_floor += area;
                self.tally.ridge += melt;
                for c in [e.cells.0, e.cells.1] {
                    self.tally.volcanic[c as usize] += 0.5 * melt;
                    self.tally.carbon[c as usize] += 0.5 * melt * RIDGE_CARBON * dilution;
                }
            }
        }
    }

    /// Hot lower crust flows from high ground to low, so plateaus level off
    /// and mountains spread under their own weight, over the edge of the next
    /// plate too where continents press together.
    pub(crate) fn creep(&mut self, grid: &GeodesicGrid, dt: f64) {
        // Hot crust settles much faster than plates move.
        let steps = (dt / CREEP_STEP).ceil().max(1.0);
        for _ in 0..steps as usize {
            if !self.creep_once(grid, dt / steps) {
                break;
            }
        }
    }

    /// One short step of [`creep`](Self::creep). Returns whether any crust is
    /// soft enough to flow.
    fn creep_once(&mut self, grid: &GeodesicGrid, dt: f64) -> bool {
        let radius = self.physics.radius;
        let r2 = radius * radius;
        let temperature = self.mantle.temperature;
        let state: Vec<(f64, f64, f64)> = (0..self.parcels.len())
            .into_par_iter()
            .map(|a| {
                let p = &self.parcels[a];
                let h = p.column.thickness();
                let stiff =
                    self.physics
                        .flowing_depth(p.lid, p.column.thickness_of(GRANITE), temperature);
                let channel = (h - stiff).max(0.0);
                (self.parcel_height(a), channel, h)
            })
            .collect();
        if state.iter().all(|s| s.1 <= 0.0) {
            return false;
        }
        let mobility = 2_850.0 * self.physics.gravity / (12.0 * CRUST_VISCOSITY) * dt * MYR;
        let moves: Vec<Vec<(u32, f64)>> = (0..self.parcels.len())
            .into_par_iter()
            .map(|a| {
                let p = &self.parcels[a];
                let (height, channel, thick) = state[a];
                if channel <= 0.0 {
                    return Vec::new();
                }
                let plate = &self.plates[p.plate as usize];
                let area = grid.area(p.cell) * r2;
                grid.neighbour_range(p.cell)
                    .zip(grid.neighbours(p.cell))
                    .filter_map(|(k, &nb)| {
                        let mut b = plate.raster[nb as usize];
                        if b == NONE {
                            let x = plate.rotation.apply(grid.position(nb));
                            b = self.beside(grid, x, p.plate as usize)?;
                            if !self.parcels[b as usize].column.is_continental() {
                                return None;
                            }
                        }
                        let drop = height - state[b as usize].0;
                        if drop <= 0.0 {
                            return None;
                        }
                        let aspect = grid.edge_lengths()[k] / grid.centre_distances()[k];
                        let volume = mobility * channel.powi(3) * drop * aspect;
                        // Guard for the explicit step: never more than would
                        // level the two in one go (a metre of crust makes
                        // ~0.15 m of height).
                        let most = drop / 0.15 * area / 8.0;
                        Some((b, volume.min(most) / (thick * area)))
                    })
                    .collect()
            })
            .collect();
        for (a, list) in moves.into_iter().enumerate() {
            for (b, share) in list {
                let b = b as usize;
                let f = grid.area(self.parcels[a].cell) / grid.area(self.parcels[b].cell);
                // Only the crystalline crust flows; its cover rides on top.
                for r in [GRANITE, BASALT] {
                    let m = self.parcels[a].column.0[r] * share;
                    self.parcels[a].column.0[r] -= m;
                    self.parcels[b].column.0[r] += m * f;
                }
            }
        }
        true
    }

    /// How far the weight of a sinking slab drags down the plate's edge:
    /// the trench. (parcel, m of unloaded height)
    pub(crate) fn trench_sag(&self, grid: &GeodesicGrid) -> Vec<(usize, f64)> {
        let reach = self.physics.slab_reach();
        let spacing = grid_spacing(grid) * self.physics.radius;
        let mut out = Vec::new();
        for (a, p) in self.parcels.iter().enumerate() {
            let plate = &self.plates[p.plate as usize];
            let last = grid
                .neighbours(p.cell)
                .iter()
                .filter(|&&n| plate.raster[n as usize] == NONE)
                .map(|&n| plate.sank[n as usize])
                .fold(f32::NEG_INFINITY, f32::max) as f64;
            let ago = self.time - last;
            if ago > 15.0 || p.column.is_continental() {
                continue;
            }
            let load =
                TRENCH_LOAD * self.physics.slab_weight(p.lid, self.mantle.temperature) * reach;
            let sag = load / (MANTLE_DENSITY * self.physics.gravity * spacing);
            out.push((a, sag * (-(ago.max(0.0)) / 6.0).exp()));
        }
        out
    }
}
