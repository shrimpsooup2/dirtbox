//! One animal: its body's pools and the energy budget that moves matter
//! between them (design §7.5). Every joule absorbed ends up stored, burned or
//! handed to offspring, and every mole of carbon and nitrogen is accounted
//! for, so the budget can be checked exactly.

use dirtbox_core::Vec3;
use dirtbox_core::lineage::LineageId;
use dirtbox_grid::CellId;

use super::body::{
    BUILD_J_PER_KG, COMPONENTS, ENERGY_PER_C, FAT, FAT_J_PER_C, FAT_KG_PER_C, FIBRE, FoodKind,
    GLYCOGEN_PER_KG, LEAN_C_PER_KG, LEAN_J_PER_KG, LEAN_N_PER_KG, LEAN_PROTEIN_C, LEAN_SUGAR_C,
    LIPOGENESIS, PROTEIN, PROTEIN_C_PER_N, PROTEIN_J_PER_C, Physiology, SUGAR, SUGAR_J_PER_C,
};
use super::genome::{AnimalGenome, PartKind};

/// Fat made from a mol C of sugar, mol C (the rest of the carbon is burned).
pub const FAT_PER_SUGAR: f64 = LIPOGENESIS * SUGAR_J_PER_C / FAT_J_PER_C;
/// Sugar burned and built in per kg of lean tissue, mol C.
const SUGAR_PER_KG_BUILT: f64 = LEAN_SUGAR_C + BUILD_J_PER_KG / SUGAR_J_PER_C;
/// Most a body can grow, relative to its resting power: a well-fed young
/// mammal puts on ~1.5 W of tissue-building per W of upkeep (West et al.
/// 2001 ontogenetic growth: a 60 kg deer reaches adult size in ~2 years).
const GROWTH_SCALE: f64 = 1.5;
/// Share of a body's sugar store it keeps in reserve before growing or
/// breeding.
const RESERVE: f64 = 0.5;
/// Share of its fat store a parent keeps before provisioning offspring, and
/// the share of its own fat store a newborn is given.
const PROVISION: f64 = 0.3;
/// Lifetime energy turnover per kg that brings ageing damage to 1, J kg⁻¹
/// (mammals turn over ~10⁹ J kg⁻¹ in a life: Rubner's rate of living).
const DAMAGE_SCALE: f64 = 4.0e8;
/// How steeply the hazard of dying rises with damage (Gompertz).
const GOMPERTZ: f64 = 4.0;
/// Share of its peak lean mass a starving body can lose and live.
pub const STARVATION_LIMIT: f64 = 0.6;
/// Embryos grow by the same metabolic law as the young, a little faster per
/// unit of upkeep (West et al. 2001: a 4 kg fawn takes ~7 months).
const EMBRYO_SCALE: f64 = 1.5;
/// Size of a fertilised egg relative to the newborn it becomes.
const EGG_SHARE: f64 = 1e-6;
/// Mass of young a clutch holds per kg of gonad.
const CLUTCH_PER_GONAD: f64 = 2.0;

/// A clutch of offspring being built, carried by its parent until they are
/// ready. Amounts are totals for the clutch.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Brood {
    /// How many young.
    pub count: u32,
    /// Lean tissue built so far, kg.
    pub lean: f64,
    /// Reserves handed over, mol C.
    pub glycogen: f64,
    pub fat: f64,
}

impl Brood {
    /// The clutch split into its young; the last takes any rounding, so
    /// matter stays exact.
    pub fn young(&self) -> Vec<Brood> {
        let n = self.count.max(1);
        let one = Brood {
            count: 1,
            lean: self.lean / n as f64,
            glycogen: self.glycogen / n as f64,
            fat: self.fat / n as f64,
        };
        let mut v = vec![one; n as usize];
        let k = n as f64 - 1.0;
        v[n as usize - 1] = Brood {
            count: 1,
            lean: self.lean - k * one.lean,
            glycogen: self.glycogen - k * one.glycogen,
            fat: self.fat - k * one.fat,
        };
        v
    }

    pub fn carbon(&self) -> f64 {
        self.lean * LEAN_C_PER_KG + self.glycogen + self.fat
    }

    pub fn nitrogen(&self) -> f64 {
        self.lean * LEAN_N_PER_KG
    }

    pub fn energy(&self) -> f64 {
        self.lean * LEAN_J_PER_KG + self.glycogen * SUGAR_J_PER_C + self.fat * FAT_J_PER_C
    }
}

/// Where an animal's energy (J) and carbon (mol C) went over its life.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ledger {
    /// Energy in the body at birth.
    pub inherited: f64,
    /// Energy absorbed from food.
    pub absorbed: f64,
    /// Upkeep at rest (cells, repair).
    pub resting: f64,
    /// Extra heat made to stay warm.
    pub heating: f64,
    /// Work of moving.
    pub moving: f64,
    /// Building tissue and turning sugar into fat.
    pub building: f64,
    /// Surplus burned off when every store was full.
    pub surplus: f64,
    /// Handed to offspring.
    pub offspring: f64,
    /// Carbon in the body at birth, eaten since, breathed out, passed in
    /// dung, and handed to offspring.
    pub born_carbon: f64,
    pub eaten_carbon: f64,
    pub respired: f64,
    pub egested: f64,
    pub passed_on: f64,
}

impl Ledger {
    /// Energy spent on living (everything but storage and offspring), J.
    pub fn spent(&self) -> f64 {
        self.resting + self.heating + self.moving + self.building + self.surplus
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Death {
    /// Lost too much of its own tissue.
    Starved,
    /// Ageing damage caught up with it.
    Aged,
}

/// What happens to the world in one step of an animal's metabolism.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Flows {
    /// Carbon breathed out, mol C.
    pub co2: f64,
    /// Dung: carbon and nitrogen, mol.
    pub faeces_c: f64,
    pub faeces_n: f64,
    /// Nitrogen excreted as urea or ammonia, mol N.
    pub excreted_n: f64,
    /// An offspring ready to be born.
    pub birth: Option<Brood>,
    pub death: Option<Death>,
}

/// The surroundings of one step.
#[derive(Clone, Copy, Debug)]
pub struct Conditions {
    /// Step length, s.
    pub dt: f64,
    /// Temperature of the air or water around the body, K.
    pub surroundings: f64,
    /// Distance moved in the step, m.
    pub moved: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Animal {
    /// Unique, never reused.
    pub serial: u64,
    pub lineage: LineageId,
    pub generation: u32,
    /// Where it is on the living surface (unit vector) and which way it
    /// faces (unit tangent).
    pub position: Vec3,
    pub heading: Vec3,
    pub cell: CellId,
    /// Step level (`StepLevel`), and the sim times (quanta) of its last and
    /// next steps.
    pub level: u8,
    pub last: u64,
    pub next: u64,
    /// Lean tissue, kg, and the most it has had.
    pub lean: f64,
    pub peak_lean: f64,
    /// Stored fat, glycogen and free amino acids, mol C.
    pub fat: f64,
    pub glycogen: f64,
    pub amino: f64,
    /// Food in the gut by component, mol C.
    pub gut: [f64; COMPONENTS],
    pub brood: Brood,
    /// Age, s.
    pub age: f64,
    /// Ageing damage (1 ≈ a typical life's worth), the hazard built up from
    /// it, and the hazard at which it dies (drawn at birth).
    pub damage: f64,
    pub hazard: f64,
    pub fate: f64,
    /// Body temperature, K.
    pub temperature: f64,
    pub ledger: Ledger,
}

impl AnimalGenome {
    /// Share of adult body mass that is lean tissue.
    pub fn lean_share(&self) -> f64 {
        (1.0 - self.shares()[PartKind::Fat.index()]).max(1e-6)
    }

    /// Lean mass of an adult and of a newborn, kg.
    pub fn adult_lean(&self) -> f64 {
        self.adult_mass as f64 * self.lean_share()
    }

    pub fn offspring_lean(&self) -> f64 {
        self.offspring_mass as f64 * self.lean_share()
    }

    /// Fat stores a body of `lean` kg can hold, mol C.
    pub fn fat_capacity(&self, lean: f64) -> f64 {
        let share = self.lean_share();
        (1.0 - share) / share * lean / FAT_KG_PER_C
    }

    /// What a parent must build for one offspring: lean tissue, glycogen and
    /// fat. Its energy and matter are what breeding costs.
    pub fn offspring_needs(&self) -> Brood {
        let lean = self.offspring_lean();
        Brood {
            count: 1,
            lean,
            glycogen: GLYCOGEN_PER_KG * lean,
            fat: PROVISION * self.fat_capacity(lean),
        }
    }
}

impl Animal {
    /// A new animal made from `brood`.
    #[allow(clippy::too_many_arguments)]
    pub fn born(
        serial: u64,
        lineage: LineageId,
        generation: u32,
        position: Vec3,
        heading: Vec3,
        cell: CellId,
        brood: Brood,
        fate: f64,
        temperature: f64,
        now: u64,
    ) -> Self {
        Animal {
            serial,
            lineage,
            generation,
            position,
            heading,
            cell,
            level: 0,
            last: now,
            next: now,
            lean: brood.lean,
            peak_lean: brood.lean,
            fat: brood.fat,
            glycogen: brood.glycogen,
            amino: 0.0,
            gut: [0.0; COMPONENTS],
            brood: Brood::default(),
            age: 0.0,
            damage: 0.0,
            hazard: 0.0,
            fate,
            temperature,
            ledger: Ledger {
                inherited: brood.energy(),
                born_carbon: brood.carbon(),
                ..Ledger::default()
            },
        }
    }

    /// Body mass, kg.
    pub fn mass(&self) -> f64 {
        self.lean + self.fat * FAT_KG_PER_C
    }

    /// Carbon in the body (with gut contents and brood), mol C.
    pub fn carbon(&self) -> f64 {
        self.lean * LEAN_C_PER_KG
            + self.fat
            + self.glycogen
            + self.amino
            + self.gut.iter().sum::<f64>()
            + self.brood.carbon()
    }

    /// Nitrogen in the body (with gut contents and brood), mol N.
    pub fn nitrogen(&self) -> f64 {
        self.lean * LEAN_N_PER_KG
            + (self.amino + self.gut[PROTEIN]) / PROTEIN_C_PER_N
            + self.brood.nitrogen()
    }

    /// Energy held in the body's tissues and stores (not yet in the gut), J.
    pub fn energy(&self) -> f64 {
        self.lean * LEAN_J_PER_KG
            + self.fat * FAT_J_PER_C
            + self.glycogen * SUGAR_J_PER_C
            + self.amino * PROTEIN_J_PER_C
            + self.brood.energy()
    }

    /// Whether its stores are full (it has no appetite).
    pub fn sated(&self, phys: &Physiology) -> bool {
        self.glycogen >= phys.glycogen_capacity && self.fat >= phys.fat_capacity
    }

    /// Swallows `carbon` mol C of food holding `n_per_c` mol N per mol C.
    pub fn eat(&mut self, kind: FoodKind, carbon: f64, n_per_c: f64) {
        if carbon <= 0.0 {
            return;
        }
        for (g, s) in self.gut.iter_mut().zip(kind.composition(n_per_c)) {
            *g += carbon * s;
        }
        self.ledger.eaten_carbon += carbon;
    }

    /// Digests, pays upkeep, grows, breeds and ages over one step.
    pub fn metabolise(&mut self, g: &AnimalGenome, phys: &Physiology, c: &Conditions) -> Flows {
        let dt = c.dt;
        let mut f = Flows::default();
        if dt <= 0.0 {
            return f;
        }
        let start = self.ledger;

        // Digestion: food leaves the gut over its transit time; what the gut
        // absorbs feeds the stores, the rest is dung.
        let pass = 1.0 - (-dt / phys.transit.max(1.0)).exp();
        #[allow(clippy::needless_range_loop)]
        for k in 0..COMPONENTS {
            let out = self.gut[k] * pass;
            self.gut[k] -= out;
            let absorbed = out * phys.absorption[k];
            f.faeces_c += out - absorbed;
            if k == PROTEIN {
                f.faeces_n += (out - absorbed) / PROTEIN_C_PER_N;
            }
            self.ledger.absorbed += absorbed * ENERGY_PER_C[k];
            match k {
                SUGAR | FIBRE => self.glycogen += absorbed,
                PROTEIN => self.amino += absorbed,
                FAT => self.fat += absorbed,
                _ => {}
            }
        }

        // Upkeep. Warm-blooded bodies hold 37 °C and burn extra heat when
        // their own heat leaks away faster than they make it; cold-blooded
        // ones sit a little above their surroundings and run at whatever
        // pace that temperature allows.
        let moving = phys.transport_cost * phys.mass * c.moved;
        let moving_power = moving / dt;
        let (temperature, resting, heating) = if g.endothermy >= 0.5 {
            let made = phys.resting + moving_power;
            let loss = phys.conductance * (super::body::BODY_TEMPERATURE - c.surroundings);
            (
                super::body::BODY_TEMPERATURE,
                phys.resting,
                (loss - made).max(0.0),
            )
        } else {
            let guess = phys.resting * Physiology::thermal_factor(g, c.surroundings);
            let t = c.surroundings + (guess + moving_power) / phys.conductance.max(1e-9);
            (t, phys.resting * Physiology::thermal_factor(g, t), 0.0)
        };
        self.temperature = temperature;
        self.ledger.resting += resting * dt;
        self.ledger.heating += heating * dt;
        self.ledger.moving += moving;
        self.burn((resting + heating) * dt + moving, &mut f);

        // Free amino acids beyond what the body holds are stripped of their
        // nitrogen and kept as sugar.
        let over = self.amino - phys.amino_capacity;
        if over > 0.0 {
            self.deaminate(over, &mut f);
        }

        // Growth and breeding, paid from sugar above the reserve.
        let adult = g.adult_lean();
        let capacity =
            g.growth_rate as f64 * GROWTH_SCALE * resting / (LEAN_J_PER_KG + BUILD_J_PER_KG);
        let size_room = (1.0 - (self.lean / adult).powf(0.25)).max(0.0);
        let grow = self.buildable(phys, capacity * size_room * dt);
        if grow > 0.0 {
            self.build(grow, &mut f);
            self.lean += grow;
        }
        let gonads = phys.lean_shares[PartKind::Gonad.index()];
        if self.lean >= g.maturity as f64 * adult && gonads > 0.0 {
            self.breed(g, phys, resting, gonads, dt, &mut f);
        }

        // Sugar beyond the glycogen store becomes fat; once fat is full too,
        // the surplus is burned off as heat.
        let over = self.glycogen - phys.glycogen_capacity;
        if over > 0.0 {
            self.glycogen -= over;
            let room = (phys.fat_capacity - self.fat).max(0.0);
            let to_fat = over.min(room / FAT_PER_SUGAR);
            self.fat += to_fat * FAT_PER_SUGAR;
            f.co2 += to_fat * (1.0 - FAT_PER_SUGAR);
            self.ledger.building += to_fat * SUGAR_J_PER_C * (1.0 - LIPOGENESIS);
            let rest = over - to_fat;
            f.co2 += rest;
            self.ledger.surplus += rest * SUGAR_J_PER_C;
        }
        let over = self.fat - phys.fat_capacity;
        if over > 0.0 {
            self.fat -= over;
            f.co2 += over;
            self.ledger.surplus += over * FAT_J_PER_C;
        }

        // Ageing: damage builds with the energy turned over per kg, less
        // what repair undoes; the hazard of dying rises exponentially with
        // it (Gompertz).
        let turnover = self.ledger.spent() - start.spent();
        let d0 = self.damage;
        self.damage += turnover / phys.mass * (1.0 - 0.9 * g.repair as f64) / DAMAGE_SCALE;
        self.hazard +=
            ((GOMPERTZ * (self.damage - 1.0)).exp() - (GOMPERTZ * (d0 - 1.0)).exp()) / GOMPERTZ;
        self.age += dt;
        self.peak_lean = self.peak_lean.max(self.lean);
        if self.lean < STARVATION_LIMIT * self.peak_lean {
            f.death = Some(Death::Starved);
        } else if self.hazard >= self.fate {
            f.death = Some(Death::Aged);
        }
        self.ledger.respired += f.co2;
        self.ledger.egested += f.faeces_c;
        f
    }

    /// Builds a clutch: embryos grow by their own metabolic law, then the
    /// parent provisions them from its spare stores, then they are born.
    fn breed(
        &mut self,
        g: &AnimalGenome,
        phys: &Physiology,
        resting: f64,
        gonads: f64,
        dt: f64,
        f: &mut Flows,
    ) {
        let one = g.offspring_needs();
        if self.brood.count == 0 {
            // A new clutch: as many young as the gonads can carry.
            let carry = CLUTCH_PER_GONAD * gonads * self.lean / one.lean.max(1e-12);
            let count = carry.floor().clamp(1.0, u32::MAX as f64) as u32;
            let egg = self.buildable(phys, EGG_SHARE * one.lean * count as f64);
            if egg <= 0.0 {
                return;
            }
            self.build(egg, f);
            self.brood = Brood {
                count,
                lean: egg,
                ..Brood::default()
            };
            return;
        }
        let n = self.brood.count as f64;
        let needs = Brood {
            count: self.brood.count,
            lean: one.lean * n,
            glycogen: one.glycogen * n,
            fat: one.fat * n,
        };
        if self.brood.lean < needs.lean {
            let embryo = self.brood.lean / n;
            let per_power = resting / self.lean.max(1e-12).powf(0.75);
            let room = (1.0 - (embryo / (1.1 * one.lean)).powf(0.25)).max(0.0);
            let rate = n * EMBRYO_SCALE * GROWTH_SCALE * per_power * embryo.powf(0.75) * room
                / (LEAN_J_PER_KG + BUILD_J_PER_KG);
            let b = self.buildable(phys, (rate * dt).min(needs.lean - self.brood.lean));
            if b > 0.0 {
                self.build(b, f);
                self.brood.lean += b;
            }
            return;
        }
        let spare_sugar = (self.glycogen - RESERVE * phys.glycogen_capacity).max(0.0);
        let give = (needs.glycogen - self.brood.glycogen).clamp(0.0, spare_sugar);
        self.glycogen -= give;
        self.brood.glycogen += give;
        let spare_fat = (self.fat - PROVISION * phys.fat_capacity).max(0.0);
        let give = (needs.fat - self.brood.fat).clamp(0.0, spare_fat);
        self.fat -= give;
        self.brood.fat += give;
        if self.brood.glycogen >= needs.glycogen * (1.0 - 1e-9)
            && self.brood.fat >= needs.fat * (1.0 - 1e-9)
        {
            let brood = std::mem::take(&mut self.brood);
            self.ledger.offspring += brood.energy();
            self.ledger.passed_on += brood.carbon();
            f.birth = Some(brood);
        }
    }

    /// Pays `need` J from glycogen, then fat, then free amino acids, then by
    /// breaking down its own lean tissue.
    fn burn(&mut self, mut need: f64, f: &mut Flows) {
        let take = (need / SUGAR_J_PER_C).min(self.glycogen.max(0.0));
        self.glycogen -= take;
        f.co2 += take;
        need -= take * SUGAR_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let take = (need / FAT_J_PER_C).min(self.fat.max(0.0));
        self.fat -= take;
        f.co2 += take;
        need -= take * FAT_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let take = (need / PROTEIN_J_PER_C).min(self.amino.max(0.0));
        self.amino -= take;
        f.co2 += take;
        f.excreted_n += take / PROTEIN_C_PER_N;
        need -= take * PROTEIN_J_PER_C;
        if need <= 0.0 {
            return;
        }
        let available = self.lean.max(0.0);
        let kg = (need / LEAN_J_PER_KG).min(available);
        self.lean -= kg;
        f.co2 += kg * LEAN_C_PER_KG;
        f.excreted_n += kg * LEAN_N_PER_KG;
        need -= kg * LEAN_J_PER_KG;
        if kg >= available && need > 0.0 {
            // Nothing left to burn: the body is spent. What it could not pay
            // was never spent.
            self.ledger.resting -= need;
        }
    }

    /// Strips the nitrogen from `amount` mol C of amino acids and keeps their
    /// energy as sugar.
    fn deaminate(&mut self, amount: f64, f: &mut Flows) {
        let kept = amount * PROTEIN_J_PER_C / SUGAR_J_PER_C;
        self.amino -= amount;
        self.glycogen += kept;
        f.co2 += amount - kept;
        f.excreted_n += amount / PROTEIN_C_PER_N;
    }

    /// How much lean tissue (kg, up to `wanted`) the stores can pay for.
    fn buildable(&self, phys: &Physiology, wanted: f64) -> f64 {
        let spare = (self.glycogen - RESERVE * phys.glycogen_capacity).max(0.0);
        wanted
            .min(self.amino.max(0.0) / LEAN_PROTEIN_C)
            .min(spare / SUGAR_PER_KG_BUILT)
            .max(0.0)
    }

    /// Takes the amino acids and sugar for `kg` of lean tissue from the
    /// stores and burns the cost of building it.
    fn build(&mut self, kg: f64, f: &mut Flows) {
        self.amino -= kg * LEAN_PROTEIN_C;
        self.glycogen -= kg * SUGAR_PER_KG_BUILT;
        f.co2 += kg * (SUGAR_PER_KG_BUILT - LEAN_SUGAR_C);
        self.ledger.building += kg * BUILD_J_PER_KG;
    }
}

#[cfg(test)]
mod tests {
    use super::super::body::Medium;
    use super::*;

    fn newborn(g: &AnimalGenome) -> Animal {
        Animal::born(
            1,
            0,
            0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            0,
            g.offspring_needs(),
            1e9,
            300.0,
            0,
        )
    }

    /// Feeds an animal leaves on demand (up to its gut) for `days`.
    fn raise(a: &mut Animal, g: &AnimalGenome, days: f64, dt: f64, fed: bool) -> Vec<Flows> {
        let mut out = Vec::new();
        let steps = (days * 86_400.0 / dt) as usize;
        for _ in 0..steps {
            let phys = Physiology::new(g, a.lean, a.fat, Medium::Land, 1.0);
            if fed && !a.sated(&phys) {
                let room = (phys.gut_capacity - a.gut.iter().sum::<f64>()).max(0.0);
                a.eat(FoodKind::Leaves, room.min(phys.bite_rate * dt), 1.0 / 25.0);
            }
            let f = a.metabolise(
                g,
                &phys,
                &Conditions {
                    dt,
                    surroundings: 288.0,
                    moved: 0.2 * dt,
                },
            );
            let dead = f.death.is_some();
            out.push(f);
            if dead {
                break;
            }
        }
        out
    }

    fn check_ledger(a: &Animal) {
        let l = &a.ledger;
        let energy_in = l.inherited + l.absorbed;
        let energy_out = a.energy() + l.spent() + l.offspring;
        assert!(
            (energy_in - energy_out).abs() < 1e-9 * energy_in,
            "energy {energy_in} vs {energy_out}"
        );
        let carbon_in = l.born_carbon + l.eaten_carbon;
        let carbon_out = a.carbon() + l.respired + l.egested + l.passed_on;
        assert!(
            (carbon_in - carbon_out).abs() < 1e-9 * carbon_in,
            "carbon {carbon_in} vs {carbon_out}"
        );
    }

    #[test]
    fn a_fed_deer_grows_up_breeds_and_balances_its_books() {
        let g = AnimalGenome::browser();
        let mut a = newborn(&g);
        let n0 = a.nitrogen();
        let flows = raise(&mut a, &g, 2.5 * 365.0, 600.0, true);
        assert!(flows.iter().all(|f| f.death.is_none()));
        check_ledger(&a);
        // Nitrogen: what came in with food = body + dung + urine + young.
        let n_out: f64 = flows
            .iter()
            .map(|f| f.faeces_n + f.excreted_n + f.birth.map_or(0.0, |b| b.nitrogen()))
            .sum();
        let n_in = a.ledger.eaten_carbon / 25.0;
        assert!((n0 + n_in - a.nitrogen() - n_out).abs() < 1e-9 * n_in);
        // It grew to near adult size within ~2 years, and bred.
        assert!(
            a.lean > 0.85 * g.adult_lean(),
            "{} of {}",
            a.lean,
            g.adult_lean()
        );
        // Gestation takes months: one or two fawns a year once mature.
        let young: u32 = flows.iter().filter_map(|f| f.birth.map(|b| b.count)).sum();
        assert!((1..=4).contains(&young), "{young} young");
        // It eats a few percent of its body mass (dry) a day: ~2–4 kg for a deer.
        let eaten_per_day = a.ledger.eaten_carbon / (2.5 * 365.0) * 0.024;
        assert!(
            (0.8..5.0).contains(&eaten_per_day),
            "{eaten_per_day} kg/day"
        );
    }

    /// A well-fed adult with full stores.
    fn adult(g: &AnimalGenome) -> Animal {
        let mut a = newborn(g);
        let lean = g.adult_lean();
        a.lean = lean;
        a.peak_lean = lean;
        a.fat = g.fat_capacity(lean);
        a.glycogen = GLYCOGEN_PER_KG * lean;
        a.ledger.inherited = a.energy();
        a.ledger.born_carbon = a.carbon();
        a
    }

    #[test]
    fn starving_animals_live_off_their_reserves_then_die() {
        let fast = |g: &AnimalGenome| {
            let mut a = adult(g);
            let flows = raise(&mut a, g, 365.0, 600.0, false);
            assert_eq!(flows.last().unwrap().death, Some(Death::Starved));
            check_ledger(&a);
            flows.len() as f64 * 600.0 / 86_400.0
        };
        // A deer with full fat stores lasts weeks without food.
        let deer = fast(&AnimalGenome::browser());
        assert!((15.0..90.0).contains(&deer), "{deer} days");
        // Endurance goes as reserves over upkeep, ~M^1/4: a 1 kg body of the
        // same build lasts about a third as long.
        let mut small = AnimalGenome::browser();
        small.adult_mass = 1.0;
        let days = fast(&small);
        assert!(days < 0.6 * deer && days > 0.1 * deer, "{days} vs {deer}");
    }

    #[test]
    fn ageing_kills_and_repair_buys_time() {
        let lifespan = |repair: f32| {
            let mut g = AnimalGenome::browser();
            g.repair = repair;
            let mut a = newborn(&g);
            // The median fate (hazard ln 2).
            a.fate = std::f64::consts::LN_2;
            let flows = raise(&mut a, &g, 200.0 * 365.0, 3600.0, true);
            assert_eq!(flows.last().unwrap().death, Some(Death::Aged));
            check_ledger(&a);
            a.age / (365.25 * 86_400.0)
        };
        // Deer live 10–20 years.
        let typical = lifespan(0.5);
        assert!((8.0..30.0).contains(&typical), "{typical}");
        // Repair costs upkeep but slows the damage.
        assert!(lifespan(0.9) > 1.5 * typical);
    }
}
