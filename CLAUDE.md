# CLAUDE.md

A Rust tool that gives SBX-D reads from XOOS Demux before 1.2 the ambiguous-indel quality (`9`, Q24) that Demux 1.2 writes by default (`--ambiguous-topology-quality-mode smear`). See README.md for the background and sources. Status: the library and the oracle tools exist; there is no CLI yet. Read SCOPING.md, which has the facts and the design, before working here. The tool only smears: sequence, `YC`, `&` and `7` are written as read. Local oracle runs live in `data/oracle/` (gitignored); rerun them with `examples/synth_raw.rs` and `scripts/oracle/run_demux.sh`.

## XOOS

Source: https://github.com/Roche-AXELIOS/XOOS (`demux/`), under the XOOS Public License. Work from the documented procedure in `demux/docs/appendix.md`; ask before copying XOOS code.

## Prose

- To review a finished passage in README.md, SCOPING.md or a long doc comment, load the `reader-expectations-prose` skill (Gopen & Swan). It checks sentence and paragraph structure: what opens and closes each sentence, and gaps between sentences. The Terminology rules below still decide the names. Use it on a section at a time, not while drafting.

## Terminology

- Say SBX-D, not "Roche SBX" or bare "SBX". Demux, XOOS and tool names keep their own case.
- Quality tiers: `H` Q39 concordant, `&` Q5 discordant, `7` Q22 simplex tail, `9` Q24 ambiguous (Demux 1.2 only).

## Rust

- Edition 2021, `rust-version = "1.80"`, licence 0BSD.
- Before committing: `cargo fmt --all`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release`. CI runs the same three.
- Fixtures with Roche data are CC BY-NC 4.0; say so in a README next to them.

## Data and scripts

- Data isn't in the repo. `data/` and `output/` are gitignored.
- Run Python through `uv run --with <pkg> python ...`; the system Python has no pandas or pysam.

## Version control

GitButler (`but`); branches are `nghiaagent/<short-description>`, commits `type(scope): summary`. To keep the repository out of OneDrive, the `.git` file points to `~/.gitdirs/sbx-smearer`. Work packages are GitHub issues labelled `scoping`.
