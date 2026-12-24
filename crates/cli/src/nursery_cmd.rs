//! `dirtbox nursery`: raise the instincts of an animal by letting brains
//! compete, and write the best one down.

use std::time::Instant;

use dirtbox_organism::animal::brain::BrainGene;
use dirtbox_sim::nursery::{Nursery, NurseryOptions};

use crate::life_cmd::animal_by_name;

pub struct NurseryRun {
    pub animals: String,
    pub rounds: u32,
    /// A brain to begin with, and where to write the best one.
    pub start: Option<String>,
    pub out: Option<String>,
    pub options: NurseryOptions,
}

pub fn run(run: NurseryRun) -> Result<(), String> {
    let body = animal_by_name(&run.animals)?;
    let start = match &run.start {
        Some(path) => {
            let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
            Some(BrainGene::read(&text)?)
        }
        None => None,
    };
    let began = Instant::now();
    let mut nursery = Nursery::new(body, start, run.options)?;
    println!(
        "{} homes to try brains in, after {:.0} s",
        nursery.homes(),
        began.elapsed().as_secs_f64()
    );
    println!("Energy won, in days of upkeep, compared with the same body without a brain:");
    println!("round     best   median   alive | brainless   alive |  neurons  synapses     s");
    for k in 0..run.rounds {
        let began = Instant::now();
        let r = nursery.round();
        let best = nursery.best();
        println!(
            "{:>5} {:>8.2} {:>8.2} {:>6.0}% | {:>9.2} {:>6.0}% | {:>8} {:>9} {:>5.1}",
            k + 1,
            best.score,
            r.median,
            r.alive * 100.0,
            r.brainless,
            r.brainless_alive * 100.0,
            best.brain.neurons.len(),
            best.brain.synapses.len(),
            began.elapsed().as_secs_f64()
        );
        if let Some(path) = &run.out
            && ((k + 1) % 5 == 0 || k + 1 == run.rounds)
        {
            let text = format!(
                "# Instincts of a {}, raised by `dirtbox nursery` in {} rounds.\n{}",
                run.animals,
                k + 1,
                best.brain.write()
            );
            std::fs::write(path, text).map_err(|e| format!("{path}: {e}"))?;
        }
    }
    if run.out.is_none() {
        print!("{}", nursery.best().brain.write());
    }
    Ok(())
}
