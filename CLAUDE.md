# CLAUDE.md

A Rust tool that performs indel smearing on SBX-D reads from XOOS Demux before 1.2: concordant bases at topologically ambiguous indel positions get the ambiguous duplex quality score (`9`, Q24). Demux 1.2 smears indels itself by default (`--ambiguous-topology-quality-mode smear`). See README.md for the background and sources. Status: the library and the command-line program (`src/main.rs`) are written. Read SCOPING.md, which has the facts and the design, before working here. The tool only smears: sequence, `YC`, `&` and `7` are written as read. The repository holds only the program.

## XOOS

Source: https://github.com/Roche-AXELIOS/XOOS (`demux/`), under the XOOS Public License. Work from the documented procedure in `demux/docs/appendix.md`; ask before copying XOOS code.

## Prose

- To review a finished passage in README.md, SCOPING.md or a long doc comment, load the `reader-expectations-prose` skill (Gopen & Swan). It checks sentence and paragraph structure: what opens and closes each sentence, and gaps between sentences. The Terminology rules below still decide the names. Use it on a section at a time, not while drafting.

## Terminology

- Say SBX-D, not "Roche SBX" or bare "SBX". Demux, XOOS and tool names keep their own case.
- Describe the tool by what it does: indel smearing, which marks topologically ambiguous concordant bases. Don't describe it as giving reads Demux 1.2's quality scores. Roche's wording is in the Demux appendix ("Indel smearing") and the `--ambiguous-topology-quality-mode` help.
- Base types, as Roche names them, with their quality: `H` Q39 concordant, `9` Q24 ambiguous duplex (Demux 1.2 only), `&` Q5 discordant, `7` Q22 simplex tail. Use these names in prose; code identifiers use the first word (`simplex`, `concordant`, `discordant`, `ambiguous`).
- A discordant base is a mismatch (R1 and R2 have different bases) or an indel (only one strand has a base), as in Roche's lookup table ("Discordant (mismatch)"). Say indel, not "strand indel" or "substitution".
- YC parts, as Roche names them: left overhang, duplex segment, right overhang, split by two delimiters (`+`, `-`). In the duplex segment, numbers are runs of concordant bases and letters are discordant bases.
- The smear's two passes, from the Demux appendix: the grouping pass and the marking pass. A run of adjacent indels is an indel block.
- A read that fails a check is a rejected read: the smear rejects it, for a reject reason whose key (`SmearError::key`) is what users see. Don't say refused, bad or skipped. The default mode is strict (the run stops at the first rejected read); `--lenient` writes rejected reads unchanged. A read that passed the checks is a smeared read. The JSON in `OUT.summary.json` is the summary, not a report or metrics.

## Rust

- Edition 2024, `rust-version = "1.100"`, licence MIT.
- Before committing: `cargo fmt --all`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release`. CI runs the same three.
- Fixtures with Roche data are CC BY-NC 4.0; say so in a README next to them.

## Coding style

Adapted from the coding style in posit-dev/ark's and posit-dev/air's AGENTS.md.

- Avoid `.unwrap()` and `.expect()`. For truly unrecoverable errors, use an explicit `match` with a `panic!` branch. For recoverable errors, propagate with `?`.
- For error messages, prefer inline format arguments: `format!("Message: {err}")`, not `format!("Message: {}", err)`.
- When a `match` expression is the last expression in a function, omit `return` in its arms and let it be the function's value.
- Use `return` mainly for early exits. Keep the main logic as unnested as possible: prefer `let ... else` to return early or `continue` a loop, over `if let`.
- Prefer returning a structured enum (`Changed`/`Unchanged`) over a boolean.
- Avoid unnecessary `.clone()`. Prefer returning `&str` over `String` from accessors so callers only allocate when they need to. Reorder operations to avoid cloning, for example build the output before consuming the source data.
- When you extract code into a function, put it below the calling function. Code should read top to bottom like a call stack, with the main logic and its context first. Use judgement where that isn't possible.
- When two code paths do analogous things, make them structurally parallel so the symmetry is visible.
- Name closure and pattern bindings after what they hold, not by a single letter. Keep names short, but disambiguate when needed: `|record| record.seq()`, not `|r| r.seq()`.
- Import with `use` rather than qualifying with `::`, unless the file already qualifies that path. Put `use` statements at file or `mod tests` level, not inside functions.
- Keep `Cargo.toml` dependencies in alphabetical order.
- Comments explain why, not what. Reference a GitHub issue when a behaviour comes from a specific bug report. Don't let comments drift from the code: when behaviour changes, update nearby comments, and when a file is renamed, update its header comment.

## Data and scripts

- Data isn't in the repo. `data/` and `output/` are gitignored.
- Run Python through `uv run --with <pkg> python ...`; the system Python has no pandas or pysam.

## Version control

GitButler (`but`); branches are `nghiaagent/<short-description>`, commits `type(scope): summary`. Commit, PR and issue titles, and when to bump the version, are set out in CONTRIBUTING.md; read it before writing any of them. To keep the repository out of OneDrive, the `.git` file points to `~/.gitdirs/sbx-smearer`. Work packages are GitHub issues labelled `scoping`.
