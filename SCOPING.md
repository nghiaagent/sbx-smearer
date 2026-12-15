# Scoping: sbx-smearer

Written 2026-12-09 from the XOOS Demux documentation and source. Work
packages are GitHub issues labelled `scoping`; each names the section here
it comes from.

## 1. Problem

Indel smearing is the Demux method for finding the other positions an indel
could occupy in the R1/R2 pairwise alignment without changing the consensus.
Concordant bases at these topologically ambiguous positions get a fourth
quality score, `9` (Q24, ambiguous duplex), instead of `H` (Q39). XOOS Demux
1.2.0 (November 2026) smears indels by default
(`--ambiguous-topology-quality-mode smear`). SBX-D reads from Demux before
1.2 have not been smeared: they carry only `H` (Q39), `&` (Q5) and `7` (Q22).

sbx-smearer performs indel smearing on those reads, as Demux 1.2 does in
`smear` mode (section 4.1). It reads and writes FASTQ. `smear-override` is
out of scope.

## 2. What Demux does

Read from the XOOS source through `gh api` at tags 1.1.0 and 1.2.0. XOOS is
under the XOOS Public License; it was read to understand behaviour, and none
of its code is copied. Paths are under `demux/` in Roche-AXELIOS/XOOS.

### 2.1 Pipeline order in 1.2

`src/task/alignment.cpp`, `ComputeConsensus`:

1. Split the raw read at the hairpin. R1 keeps the runway and start adapter;
   R2 keeps the end adapter.
2. Align R1 to R2.
3. Build the untrimmed consensus and find the start-adapter trim offset.
4. Length filter, then optional strand classification.
5. `SmearAlignment`.
6. Build the quality string and YC together from the final pairwise alignment,
   skipping ops before the trim offset.

YC is built after the smear has moved indels. Accordingly, 1.2 output
differs from older output in YC letter positions and `&` positions as well
as in `9`s. With no strand index, `smear` groups indels right and then marks
while sweeping left, leaving indels left-anchored. In `none` mode they end
right-grouped.

### 2.2 Pairwise alignment and YC

- One op per consensus position: match, mismatch, insertion, deletion.
  I vs D depends on which strand is the reference: R1, unless R2 is longer.
- YC letters are always table[R1 base][R2 base], with R2 complemented onto
  the consensus strand. R1 has a base and R2 a gap: `I P J X` for A C G T.
  R1 a gap and R2 a base: `L Q O Z`. Mismatches use the 12 mismatch
  letters. `X` means "R1 has T, R2 has a gap", not a mismatch.
- YC is `[simplex tail count]` then `+` (or `-` if swapped), runs and letters,
  then a trailing `+`.
- At a mismatch the consensus takes R1's base; at an indel, the base
  of the strand that has one.

### 2.3 Smear details

- Only the duplex part is smeared. The 5′ simplex tail is never masked or
  moved and always gets `7`.
- Demux computes the mask on the untrimmed alignment and trims the start
  adapter afterwards. Trimming can cut a masked run, leaving partial `9`s
  at the read start.
- Discordant (`&`) and simplex tail (`7`) qualities take precedence over `9`.
- The mask depends on where the aligner first placed the indels. A hand
  trace of the code (group right, then mark left) on the appendix's first
  worked example gave a different mask from the documented one. Accordingly,
  expected values in the tests come from real 1.2 runs, not the appendix.

### 2.4 The aligner changed between 1.1 and 1.2

| | 1.1 | 1.2 |
|---|---|---|
| Mode | Infix | Prefix, anchored at the hairpin loop |
| Tied candidates | Rightmost end | Fewest indels |
| Loop-side tail | R1-only tail counted against the error budget | None |
| Traceback starts | At the loop end | At the start-adapter end |

Both are Myers bit-vector unit-cost edit distance (edlib-style) with budget
k = 1 + floor(rate × min(len R1, len R2)), rate 0.1 by default. Neither
uses raw base qualities. Because the aligner changed, 1.2 output can differ
from 1.1 in sequence, length, simplex tail length and pass/fail for reasons
other than smear.

## 3. Data

Input FASTQs carry YC in the header comment, after a TAB or a space. The
reader accepts either and writes back whichever it read.

Test data stays out of git. Tests read it from `SBX_SMEARER_TESTDATA`
(default `./data`, gitignored) and skip when it is absent. The HG002
fixture, `data/HG002_sbx.fastq.gz`, is 10k reads of public HG002 SBX-D data
(CC BY-NC).

## 4. Design

### 4.1 Conversion

sbx-smearer rebuilds the R1/R2 alignment of each read from its sequence and
YC, runs the two smear passes on it and turns the concordant bases they
mark from `H` into `9`. The sequence, YC, `&` and `7` bases are written as
read. The input YC came from an infix aligner like Demux 1.1's, so the passes
run in the order Demux uses for infix alignments: group left, then mark
while sweeping right. Demux 1.2's prefix aligner uses the mirror image.

Demux 1.2 also writes the moved indels back into YC and `&`, and its aligner
can place indels differently from the instrument's. sbx-smearer does
neither. Against real Demux 1.2 output for the same reads, bases below Q30
matched for ~99.9% of bases.

Strand detection (`--strand-index`) is not supported; default anchoring
only.

### 4.2 Interface

```
sbx-smearer [IN] [-o OUT] [--lenient] [-t N]
    [--output-quality-scores 7H&9]
    [--summary summary.json] [--diff diff.tsv.gz] [--metrics metrics.tsv]
```

- **Input and output**, seqtk-style:
  - One input per run: a path, or `-`/nothing for stdin.
  - FASTQ goes to stdout unless `-o` is given.
  - gzip is detected from the magic bytes on input.
  - Output is gzipped when `-o` ends in `.gz` or with `--gzip`.
  - Reports go only to files named by flags; messages go to stderr.
  - Several files go through xargs or GNU parallel, not a directory mode.
- **Strict by default.** The run stops with the read name and reason on:
  - a missing YC
  - a YC that doesn't parse
  - a YC expansion that doesn't match the read length
  - a `9` (Q24): the read has already been smeared, for example
    `read already has base qualities for ambiguous duplex bases (Q24 at base
    41)`; counted under its own reason (`already_smeared`) in `--summary`
  - any other quality outside the three quality scores Demux 1.1 writes

  `--lenient` writes such reads unchanged and counts them. Demux 1.2 run with
  `--ambiguous-topology-quality-mode none` writes no `9`s, so its reads pass
  this check and are smeared as if they came from an older Demux.
- **Quality scores.** `--output-quality-scores` sets the four quality scores
  written, in the order of Demux 1.2's `--quality-score-overrides`: simplex
  tail, concordant, discordant, ambiguous duplex (default `7H&9`). Every base
  is rewritten from its base type, so all four change, not only Q24. The input
  is always checked against Demux's defaults (Q22 `7`, Q39 `H`, Q5 `&`, with
  `9` meaning already smeared); input written with other quality scores fails
  strict mode. All the reads checked so far use the defaults.
- **Reports:**
  - `--summary`: JSON with counts by reason, bases turned to `9`, version,
    options and runtime.
  - `--diff`: per-read TSV with old and new quality where they changed.
  - `--metrics`: TSV using Demux 1.2 row names (`duplex_bases`,
    `ambiguous_duplex_bases`, percentages).
- **Headers** are written as read. There is no provenance tag on reads.
- **Threads:** `-t N` processes ordered chunks with rayon and uses
  multi-threaded gzip. Output order equals input order.

### 4.3 Code

Written:

- `src/yc.rs`: the YC parser.
- `src/alignment.rs`: the R1/R2 pairwise alignment rebuilt from YC.
- `src/smear.rs`: the group and mark passes and the new qualities.
- `src/fastq.rs`: FASTQ reading and writing that keeps the header.

Still to write: `src/cli.rs`, `src/report.rs`.

## 5. Tests

- **Unit, in CI, synthetic only:**
  - YC parsing of known tags, and expansion equals the read length.
  - R1/R2 rebuilt from YC reproduce the consensus.
  - The appendix examples, with expected values from real Demux 1.2 runs
    rather than the appendix text.
  - One strict-mode error per reason.
  - Quality-override mapping.
- **Property, with proptest:**
  - Only concordant `H` becomes `9`; `&` and `7` are unchanged.
  - The simplex tail is never smeared.
  - A read without indels is unchanged.
  - A `--lenient` run on its own output leaves qualities unchanged.
- **Local data, skipped without `SBX_SMEARER_TESTDATA`:**
  - HG002 passes strict mode.
- **Runtime** is timed on one full library (about 140 M reads, `-t 8`).
- **CI:** `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings`,
  `cargo test --release`.
