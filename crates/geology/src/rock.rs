//! Rock columns: how much of each kind of rock lies under a square metre.

/// Kinds of rock the model keeps apart, because they float, wear and weather
/// differently.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Rock {
    /// Light, silica-rich continental rock, made by re-melting at subduction
    /// zones.
    Granite,
    /// Dense, dark rock straight from the mantle: ocean floor, flood basalts
    /// and the lower crust of continents.
    Basalt,
    /// Mud, sand and the rocks made from them.
    Sediment,
    /// Limestone: where weathering locks up carbon dioxide.
    Carbonate,
}

pub const ROCKS: usize = 4;
pub const GRANITE: usize = 0;
pub const BASALT: usize = 1;
pub const SEDIMENT: usize = 2;
pub const CARBONATE: usize = 3;

/// Density of each rock in the crust, kg m⁻³.
pub const DENSITY: [f64; ROCKS] = [2_750.0, 2_950.0, 2_550.0, 2_700.0];

/// How fast rivers wear each rock down, relative to granite.
pub const ERODIBILITY: [f64; ROCKS] = [1.0, 1.3, 4.0, 2.0];

/// How fast each rock weathers and draws down CO₂, relative to average
/// continental crust. Basalt weathers several times faster than granite
/// (Dessert et al. 2003); limestone weathering takes up CO₂ only until the
/// limestone settles out again in the sea, so over geologic time it counts
/// for nothing.
pub const WEATHERABILITY: [f64; ROCKS] = [0.7, 4.0, 1.0, 0.0];

/// Mass of CaCO₃ per mole of carbon, kg.
pub const CARBONATE_PER_MOL: f64 = 0.100_09;

impl Rock {
    pub const ALL: [Rock; ROCKS] = [Rock::Granite, Rock::Basalt, Rock::Sediment, Rock::Carbonate];

    pub fn index(self) -> usize {
        self as usize
    }

    pub fn label(self) -> &'static str {
        match self {
            Rock::Granite => "Granite",
            Rock::Basalt => "Basalt",
            Rock::Sediment => "Sediment",
            Rock::Carbonate => "Limestone",
        }
    }
}

/// Mass of each rock in a crustal column, kg m⁻².
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Column(pub [f64; ROCKS]);

impl Column {
    /// A column from layer thicknesses, m.
    pub fn from_thickness(t: [f64; ROCKS]) -> Self {
        Column(std::array::from_fn(|i| t[i] * DENSITY[i]))
    }

    /// Thickness of one rock, m.
    pub fn thickness_of(&self, rock: usize) -> f64 {
        self.0[rock] / DENSITY[rock]
    }

    /// Crustal thickness, m.
    pub fn thickness(&self) -> f64 {
        (0..ROCKS).map(|i| self.0[i] / DENSITY[i]).sum()
    }

    /// Total mass, kg m⁻².
    pub fn mass(&self) -> f64 {
        self.0.iter().sum()
    }

    /// Mass of everything but limestone, kg m⁻². Limestone's mass comes and
    /// goes with carbon, which has its own account.
    pub fn silicate_mass(&self) -> f64 {
        self.mass() - self.0[CARBONATE]
    }

    /// Adds `other` scaled by `factor`.
    pub fn add(&mut self, other: &Column, factor: f64) {
        for i in 0..ROCKS {
            self.0[i] += other.0[i] * factor;
        }
    }

    pub fn scaled(&self, factor: f64) -> Column {
        Column(std::array::from_fn(|i| self.0[i] * factor))
    }

    /// Whether this is continental crust: mostly thick, light rock.
    pub fn is_continental(&self) -> bool {
        self.thickness_of(GRANITE) > 12_000.0
    }

    /// The rock at the surface. Loose cover hides what lies beneath once it
    /// is thick enough to blanket the relief.
    pub fn surface_rock(&self) -> Rock {
        if self.thickness_of(SEDIMENT) + self.thickness_of(CARBONATE) > 500.0 {
            if self.0[CARBONATE] > self.0[SEDIMENT] {
                Rock::Carbonate
            } else {
                Rock::Sediment
            }
        } else if self.thickness_of(GRANITE) > 0.25 * self.thickness() {
            Rock::Granite
        } else {
            Rock::Basalt
        }
    }

    /// Shares of the exposed surface made of each rock. Cover hides the
    /// basement gradually, with an e-folding thickness of 300 m. Bare
    /// basement shows granite and basalt as they are mixed.
    pub fn exposure(&self) -> [f64; ROCKS] {
        let cover = self.thickness_of(SEDIMENT) + self.thickness_of(CARBONATE);
        let covered = 1.0 - (-cover / 300.0).exp();
        let (s, c) = (self.0[SEDIMENT], self.0[CARBONATE]);
        let (g, b) = (self.0[GRANITE], self.0[BASALT]);
        // On continents the basalt is lower crust, out of sight, until most
        // of the light rock is gone.
        let basalt = if g + b > 0.0 {
            (b / (g + b)).powi(2)
        } else {
            1.0
        };
        let loose = if s + c > 0.0 { s / (s + c) } else { 1.0 };
        [
            (1.0 - covered) * (1.0 - basalt),
            (1.0 - covered) * basalt,
            covered * loose,
            covered * (1.0 - loose),
        ]
    }

    /// Weathering per unit of runoff, relative to average continental crust.
    pub fn weatherability(&self) -> f64 {
        let e = self.exposure();
        (0..ROCKS).map(|i| e[i] * WEATHERABILITY[i]).sum()
    }

    /// Ease of river erosion, relative to granite.
    pub fn erodibility(&self) -> f64 {
        let e = self.exposure();
        (0..ROCKS).map(|i| e[i] * ERODIBILITY[i]).sum()
    }

    /// Removes up to `mass` kg m⁻² from the top of the column (loose cover
    /// first, then basement as it is mixed) and returns what was removed.
    pub fn strip(&mut self, mass: f64) -> Column {
        let mut out = Column::default();
        let mut left = mass.max(0.0);
        for group in [[SEDIMENT, CARBONATE], [GRANITE, BASALT]] {
            let have = self.0[group[0]] + self.0[group[1]];
            if have <= 0.0 || left <= 0.0 {
                continue;
            }
            let share = (left / have).min(1.0);
            for r in group {
                let m = self.0[r] * share;
                self.0[r] -= m;
                out.0[r] += m;
                left -= m;
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stripping_conserves_mass_and_takes_cover_first() {
        let mut c = Column::from_thickness([20_000.0, 8_000.0, 500.0, 100.0]);
        let before = c.mass();
        let cover = c.0[SEDIMENT] + c.0[CARBONATE];
        let out = c.strip(0.5 * cover);
        assert_eq!(out.0[GRANITE], 0.0);
        assert!((c.mass() + out.mass() - before).abs() < 1e-6);
        let out = c.strip(cover);
        assert!(out.0[GRANITE] > 0.0);
        assert!(c.0[SEDIMENT].abs() < 1e-6);
        let all = c.strip(f64::MAX);
        assert!(all.mass() > 0.0 && c.mass() < 1e-3);
    }

    #[test]
    fn exposure_sums_to_one() {
        for t in [
            [30_000.0, 8_000.0, 0.0, 0.0],
            [0.0, 7_000.0, 50.0, 50.0],
            [0.0, 0.0, 0.0, 0.0],
            [10_000.0, 0.0, 3_000.0, 0.0],
        ] {
            let e = Column::from_thickness(t).exposure();
            assert!((e.iter().sum::<f64>() - 1.0).abs() < 1e-12, "{e:?}");
        }
    }
}
