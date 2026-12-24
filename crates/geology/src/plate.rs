//! Rigid plates: rotations on the sphere, slabs, and the balance of forces
//! that sets how fast each plate turns.

use dirtbox_core::Vec3;
use dirtbox_grid::CellId;

/// Marks an empty cell in a plate's raster.
pub const NONE: u32 = u32::MAX;

/// A rotation of the sphere (unit quaternion).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rotation {
    pub w: f64,
    pub v: Vec3,
}

impl Rotation {
    pub const IDENTITY: Rotation = Rotation {
        w: 1.0,
        v: Vec3::ZERO,
    };

    /// Rotation by the length of `r` (radians) about its direction.
    pub fn from_vector(r: Vec3) -> Self {
        let angle = r.length();
        if angle < 1e-300 {
            return Self::IDENTITY;
        }
        let (s, c) = (0.5 * angle).sin_cos();
        Rotation {
            w: c,
            v: r * (s / angle),
        }
    }

    /// This rotation followed by `after`.
    pub fn then(self, after: Rotation) -> Rotation {
        let (a, b) = (after, self);
        let w = a.w * b.w - a.v.dot(b.v);
        let v = b.v * a.w + a.v * b.w + a.v.cross(b.v);
        let n = 1.0 / (w * w + v.dot(v)).sqrt();
        Rotation { w: w * n, v: v * n }
    }

    pub fn inverse(self) -> Rotation {
        Rotation {
            w: self.w,
            v: -self.v,
        }
    }

    pub fn apply(self, p: Vec3) -> Vec3 {
        let t = self.v.cross(p) * 2.0;
        p + t * self.w + self.v.cross(t)
    }
}

/// One piece of ocean floor that has sunk under another plate and still
/// hangs from its own.
#[derive(Clone, Debug)]
pub struct Slab {
    /// Where it went down, in the plate's own frame (unit vector).
    pub position: Vec3,
    /// Direction it pulls its plate, in the plate's frame (unit tangent).
    pub direction: Vec3,
    /// Weight in the mantle, N.
    pub weight: f64,
    /// Area, m².
    pub area: f64,
    /// Depth reached, m.
    pub depth: f64,
    /// Id of the plate it dives beneath.
    pub under: u32,
}

/// A rigid piece of lithosphere. Its crust is stored in the plate's own
/// frame, on a copy of the grid that turns with it, so drifting never blurs
/// or loses rock.
#[derive(Clone, Debug)]
pub struct Plate {
    /// Unique id, never reused.
    pub id: u32,
    /// Turns the plate's frame to the world's.
    pub rotation: Rotation,
    /// Angular velocity in the mantle's frame, rad per Myr, world axes.
    pub spin: Vec3,
    /// Extra torque from the player, N m, world axes, and when it ends (Myr).
    pub nudge: Vec3,
    pub nudge_until: f64,
    /// When the plate came to be, Myr.
    pub born: f64,
    /// Parcel in each frame cell, or [`NONE`].
    pub(crate) raster: Vec<u32>,
    /// When each frame cell last sank at a trench, Myr.
    pub(crate) sank: Vec<f32>,
    pub(crate) slabs: Vec<Slab>,
    /// Bounding cap of the plate's parcels, in its frame.
    pub(crate) centre: Vec3,
    pub(crate) cos_reach: f64,
    /// Parcels on the plate, and their area in steradians.
    pub cells: usize,
    pub area: f64,
}

impl Plate {
    pub fn new(id: u32, cells: usize, born: f64) -> Self {
        Self {
            id,
            rotation: Rotation::IDENTITY,
            spin: Vec3::ZERO,
            nudge: Vec3::ZERO,
            nudge_until: f64::NEG_INFINITY,
            born,
            raster: vec![NONE; cells],
            sank: vec![f32::NEG_INFINITY; cells],
            slabs: Vec::new(),
            centre: Vec3::new(0.0, 0.0, 1.0),
            cos_reach: -1.0,
            cells: 0,
            area: 0.0,
        }
    }

    /// Whether the plate's bounding cap reaches a point of its frame.
    pub(crate) fn may_cover(&self, frame_point: Vec3) -> bool {
        self.centre.dot(frame_point) >= self.cos_reach
    }

    pub(crate) fn parcel_at(&self, cell: CellId) -> Option<u32> {
        let p = self.raster[cell as usize];
        (p != NONE).then_some(p)
    }
}

/// Symmetric 3×3 matrix: how much torque turns a body at unit rate.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Mobility {
    pub xx: f64,
    pub yy: f64,
    pub zz: f64,
    pub xy: f64,
    pub xz: f64,
    pub yz: f64,
}

impl Mobility {
    /// Resistance `c` to motion of a patch of the sphere centred on `x`, in
    /// any direction: torque = c·(ω − x(x·ω)), plus the resistance of the
    /// patch to spinning on the spot. `spread` is the patch's mean square
    /// distance from its centre, rad² (a disc of area A has A/2π).
    pub fn patch(x: Vec3, c: f64, spread: f64) -> Self {
        let mut m = Self::surface(x, c);
        m.add(&Self::axial(x, c * spread));
        m
    }

    /// Resistance of a point: a patch of no size.
    pub fn surface(x: Vec3, c: f64) -> Self {
        Self {
            xx: c * (1.0 - x.x * x.x),
            yy: c * (1.0 - x.y * x.y),
            zz: c * (1.0 - x.z * x.z),
            xy: -c * x.x * x.y,
            xz: -c * x.x * x.z,
            yz: -c * x.y * x.z,
        }
    }

    /// Resistance `c` to turning about the axis `a` only.
    pub fn axial(a: Vec3, c: f64) -> Self {
        Self {
            xx: c * a.x * a.x,
            yy: c * a.y * a.y,
            zz: c * a.z * a.z,
            xy: c * a.x * a.y,
            xz: c * a.x * a.z,
            yz: c * a.y * a.z,
        }
    }

    pub fn add(&mut self, o: &Mobility) {
        self.xx += o.xx;
        self.yy += o.yy;
        self.zz += o.zz;
        self.xy += o.xy;
        self.xz += o.xz;
        self.yz += o.yz;
    }

    pub fn apply(&self, w: Vec3) -> Vec3 {
        Vec3::new(
            self.xx * w.x + self.xy * w.y + self.xz * w.z,
            self.xy * w.x + self.yy * w.y + self.yz * w.z,
            self.xz * w.x + self.yz * w.y + self.zz * w.z,
        )
    }

    fn rows(&self) -> [[f64; 3]; 3] {
        [
            [self.xx, self.xy, self.xz],
            [self.xy, self.yy, self.yz],
            [self.xz, self.yz, self.zz],
        ]
    }
}

/// Coupled torque balance of several plates: Σ resistance·spin = torque.
pub struct TorqueBalance {
    n: usize,
    matrix: Vec<f64>,
    torque: Vec<f64>,
}

impl TorqueBalance {
    pub fn new(plates: usize) -> Self {
        let n = 3 * plates;
        Self {
            n,
            matrix: vec![0.0; n * n],
            torque: vec![0.0; n],
        }
    }

    pub fn add_torque(&mut self, plate: usize, t: Vec3) {
        self.torque[3 * plate] += t.x;
        self.torque[3 * plate + 1] += t.y;
        self.torque[3 * plate + 2] += t.z;
    }

    /// Adds `m` to the block coupling `row` plate to `col` plate's spin.
    pub fn add_resistance(&mut self, row: usize, col: usize, m: &Mobility, sign: f64) {
        for (i, r) in m.rows().iter().enumerate() {
            for (j, v) in r.iter().enumerate() {
                self.matrix[(3 * row + i) * self.n + 3 * col + j] += sign * v;
            }
        }
    }

    /// Solves for the spins (rad s⁻¹) by Gaussian elimination with partial
    /// pivoting.
    pub fn solve(mut self) -> Vec<Vec3> {
        let n = self.n;
        let m = &mut self.matrix;
        let b = &mut self.torque;
        for k in 0..n {
            let pivot = (k..n)
                .max_by(|&i, &j| {
                    m[i * n + k]
                        .abs()
                        .total_cmp(&m[j * n + k].abs())
                        .then(j.cmp(&i))
                })
                .unwrap();
            if m[pivot * n + k].abs() < 1e-300 {
                continue; // guard: a plate with nothing holding it stays put
            }
            if pivot != k {
                for j in 0..n {
                    m.swap(k * n + j, pivot * n + j);
                }
                b.swap(k, pivot);
            }
            for i in k + 1..n {
                let f = m[i * n + k] / m[k * n + k];
                if f != 0.0 {
                    for j in k..n {
                        m[i * n + j] -= f * m[k * n + j];
                    }
                    b[i] -= f * b[k];
                }
            }
        }
        for k in (0..n).rev() {
            let mut s = b[k];
            for j in k + 1..n {
                s -= m[k * n + j] * b[j];
            }
            let d = m[k * n + k];
            b[k] = if d.abs() < 1e-300 { 0.0 } else { s / d };
        }
        b.chunks(3).map(|c| Vec3::new(c[0], c[1], c[2])).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotations_compose_and_invert() {
        let p = Vec3::new(0.3, -0.5, 0.8).normalized();
        let a = Rotation::from_vector(Vec3::new(0.0, 0.0, 0.7));
        let b = Rotation::from_vector(Vec3::new(0.4, 0.1, 0.0));
        let q = a.then(b).apply(p);
        let r = b.apply(a.apply(p));
        assert!((q - r).length() < 1e-12);
        assert!((a.inverse().apply(a.apply(p)) - p).length() < 1e-12);
        // A quarter turn about z takes x to y.
        let quarter = Rotation::from_vector(Vec3::new(0.0, 0.0, std::f64::consts::FRAC_PI_2));
        let y = quarter.apply(Vec3::new(1.0, 0.0, 0.0));
        assert!((y - Vec3::new(0.0, 1.0, 0.0)).length() < 1e-12);
    }

    #[test]
    fn balance_couples_plates() {
        // Two plates resisted by drag; torque on one drags the other along
        // through their shared boundary.
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let mut b = TorqueBalance::new(2);
        let mut drag = Mobility::surface(x, 1.0);
        drag.add(&Mobility::surface(y, 1.0));
        for p in 0..2 {
            b.add_resistance(p, p, &drag, 1.0);
        }
        let joint = Mobility::surface(x, 0.5);
        for (r, c, s) in [(0, 0, 1.0), (1, 1, 1.0), (0, 1, -1.0), (1, 0, -1.0)] {
            b.add_resistance(r, c, &joint, s);
        }
        b.add_torque(0, Vec3::new(0.0, 0.0, 3.0));
        let w = b.solve();
        assert!(w[0].z > w[1].z && w[1].z > 0.0, "{w:?}");
        // Balance holds: total torque = total drag.
        let total = drag.apply(w[0]) + drag.apply(w[1]);
        assert!((total - Vec3::new(0.0, 0.0, 3.0)).length() < 1e-9);
    }
}
