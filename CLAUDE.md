# Dirtbox: working notes for Claude

Dirtbox is a planet-scale life simulator in Rust. Read `docs/DESIGN.md` first:
its design principles (§1) are binding, and its roadmap (§13) says what each
phase must deliver.

## How to change the simulation

- **Fix causes, not symptoms (the owner's standing rule).** When results look
  unrealistic, trace them to the mechanism that is missing or wrong, and model
  that mechanism more faithfully. Don't add caps, clamps, fudge factors or
  special cases that hide the outcome. Diagnose first (instrument one cell,
  compare against real-world numbers), then change the physics or biology.
  Purely numerical guards (e.g. never removing more of a pool than it holds)
  are allowed; comment them as guards.
- **Simulate constraints, not behaviours.** No scripted behaviour; costs,
  physics and generic actions only.
- **Conserve matter and energy.** Carbon (and N, P, water) bookkeeping must
  stay exact; tests check it.
- **Determinism.** Same seed and inputs → same state hash. Parallel code
  writes per cell and reduces in a fixed order; randomness comes from
  `Rng::stream(seed, domain, entity, tick)`.

## Building and testing

- `cargo test --release --workspace` (tests are optimised; the exit tests in
  `crates/*/tests/phaseN_exit.rs` are the phase acceptance checks).
- `cargo clippy --workspace --all-targets` and `cargo fmt --all` before
  committing.
- `cargo run --release --bin dirtbox -- life --preset earth --plants mix --years 15`
  is a quick headless look at vegetation; add `--animals grazer` to release
  snails after three planet years, or use `--preset early` for the microbial era.
- `cargo run --release --bin dirtbox -- geology --preset earth --myr 100 --step 20`
  grows a tectonic world and prints its plates, volcanoes and weathering. Worlds
  grow by plate tectonics by default; add `--noise-terrain true` to `life` for a
  quick random landscape.
- The viewer is `cargo run --release -p dirtbox-viewer` (OpenGL 3.3).

## Conventions

- SI units everywhere; doc comments give units for every field.
- Keep the sim core headless: rendering lives only in `crates/viewer`.
- Docs (`docs/DESIGN.md`, `README.md`) are updated with each phase: status,
  an "as built" section, and the decisions log.
