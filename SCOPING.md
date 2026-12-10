# Scoping: sbx-smearer

Written 2026-12-09 from the XOOS Demux documentation and source, the sibling
repos and the SBX-D data on Acacia. Work packages are GitHub issues labelled
`scoping`; each names the section here it comes from.

Sibling repos referenced by path are siblings of this repo's directory:
`roche-sbx-scripts`, `roche-sbx-analysis`, `maganalysiscompare`, `sbxmag`,
`sbx-aln-polisher`.

## 1. Problem

XOOS Demux 1.2.0 (November 2026) runs `--ambiguous-topology-quality-mode
smear` by default. Concordant duplex bases that a strand indel could occupy
without changing the consensus get a fourth quality, `9` (Q24), instead of
`H` (Q39). The SBX-D reads in this project were produced on the instrument
by `ppa2bam` 18.2.4 (CRAM `@PG`) and carry only `H` (Q39), `&` (Q5) and `7`
(Q22).

sbx-smearer gives those reads the ambiguous quality Demux 1.2 writes in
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
6. Build the quality string and YC together from the final alignment array,
   skipping ops before the trim offset.

YC is built after the smear has moved indels. Accordingly, 1.2 output
differs from older output in YC letter positions and `&` positions as well
as in `9`s. With no strand index, `smear` groups indels right and then marks
while sweeping left, leaving indels left-anchored. In `none` mode they end
right-grouped.

### 2.2 Alignment array and YC

- One op per consensus position: match, mismatch, insertion, deletion.
  I vs D depends on which strand is the reference: R1, unless R2 is longer.
- YC letters are always table[R1 base][R2 base], with R2 complemented onto
  the consensus strand. R1 has a base and R2 a gap: `I P J X` for A C G T.
  R1 a gap and R2 a base: `L Q O Z`. Mismatches use the 12 substitution
  letters. `X` means "R1 has T, R2 has a gap", not a mismatch.
- YC is `[simplex count]` then `+` (or `-` if swapped), runs and letters,
  then a trailing `+`.
- At a mismatch the consensus takes R1's base; at a strand indel, the base
  of the strand that has one.

### 2.3 Smear details

- Only the duplex part is smeared. The 5′ simplex tail is never masked or
  moved and always gets `7`.
- Demux computes the mask on the untrimmed alignment and trims the start
  adapter afterwards. Trimming can cut a masked run, leaving partial `9`s
  at the read start.
- Discordant (`&`) and simplex (`7`) qualities take precedence over `9`.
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
from 1.1 in sequence, length, simplex length and pass/fail for reasons
other than smear.

### 2.5 Raw read layout and the containers

SBX-D raw read (`resources/adapter-design-bundle/adapter-config.json5`):

```
CAACAAT GCACCTGACGTACGCT <R1> A <SID> ATGTATG <revcomp SID> T <R2> AGCGTACGTCAGGTGC [TGAAGAGC]
```

SIDs are 12-mers in the bundle's `sids/hpsid.fa`. The read name ends in
`|N`, the HPSID index (50918402C is HPSID_005, 50918124F is HPSID_004).
The trailing `TGAAGAGC` made no difference to Demux output and is left off
synthetic raw reads.

Demux rejects a synthetic read when the raw read or the trimmed consensus
is shorter than 50, the edit distance is over budget, the strand region is
longer than 1344 or the YC is 1346 or longer. Because N handling was unclear
from the source, synthetic reads use ACGT only.

Demux images are public and pull anonymously:
`ghcr.io/roche-axelios/xoos/demux:{1.0.0,1.1.0,1.2.0}`. They are
linux/amd64, the binary is `/apps/demux`, there is no ENTRYPOINT and the
bundle is at `/resources/adapter-design-bundle.zip`. Option names differ:

| | 1.1 | 1.2 |
|---|---|---|
| Input | `--input` | `--reads` |
| Output | `--out-dir` | `--output-dir` |
| Error rate | `--max-error-rate-percent 10` | `--max-pairwise-error-rate 0.1` |
| Adapter design | Defaults to SBX-D | `--adapter-design-name SBX-D` (required) |

Both append `:<bitflag>|<sid>` to FASTQ read names.

## 3. Data

| Data | Location | YC? |
|---|---|---|
| 2 Gb subsamples (what the experiments use) | `pawsey1426:nghiaagent-roche-sbx-outputs/experiment_runs/subsample-default/subsampled/<id>_roche_2gb_rep_1.subsampled.fastq.gz` (2026-10-31) | Yes, after a TAB |
| Full-size FASTQs | `…/sbxmag-default-matched-subset/reads/raw/<id>_raw_other.fq.gz` (2026-09-11) | No |
| Raw CRAMs | `pawsey1172:roche-sbx/<run>_cycleNN/<id>_HPSID_NNN/<id>_HPSID_NNN_L1.cram` | Yes (BAM tag) |
| HG002 fixture | `maganalysiscompare/tests/testdata/sbx/HG002_sbx.fastq.gz` (10k reads, CC BY-NC) | Yes, after a space |

Notes:

- The FASTQ reader accepts a TAB or a space before `YC:Z:` and writes back
  whichever it read.
- The raw CRAMs are coordinate-sorted against GRCh38: human-mapped reads
  first, unmapped bacterial reads at the end.
- Full-size FASTQs with YC come from rerunning the Setonix experiment
  `roche-sbx-scripts/experiments/setonix/sbxmag-default-matched-subset`
  (pawsey1172). Restore the CRAMs to /scratch with
  `targets/setonix/restore_from_acacia.sh`, then run
  `bash experiments/setonix/sbxmag-default-matched-subset/launch.sh`
  interactively on `setonix-workflow`. Current sbxmag adds `-T YC`.
  Because /scratch is purged after about 21 days, copy the outputs to
  Acacia.
- Test data stays out of git. Tests read it from `SBX_SMEARER_TESTDATA`
  (default `./data`, gitignored) and skip when it is absent.

## 4. Design

### 4.1 Conversion

sbx-smearer rebuilds the R1/R2 alignment of each read from its sequence and
YC, runs Demux 1.2's two smear passes on it (group right, then mark while
sweeping left) and turns the concordant bases they mark from `H` into `9`.
The sequence, YC, `&` and `7` bases are written as read.

Demux 1.2 also writes the moved indels back into YC and `&`, and its aligner
can place indels differently from the instrument's. sbx-smearer does
neither. On the local oracle slices, bases below Q30 matched real Demux 1.2
output for ~99.9% of bases (`tests/local_data.rs`).

Strand detection (`--strand-index`) is not supported; default anchoring
only. Keeping smeared reads usable by sbx-aln-polisher (its strict mode
rejects Q24) is out of scope.

### 4.2 Interface

```
sbx-smearer smear [IN] [-o OUT] [--lenient] [-t N]
    [--quality-score-overrides 7H&9]
    [--summary summary.json] [--diff diff.tsv.gz] [--metrics metrics.tsv]
sbx-smearer stats [IN]
sbx-smearer compare A B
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
  - a quality outside the three tiers, including an existing `9`

  `--lenient` writes such reads unchanged and counts them.
- **Reports:**
  - `--summary`: JSON with counts by reason, bases turned to `9`, version,
    options and runtime.
  - `--diff`: per-read TSV with old and new quality where they changed.
  - `--metrics`: TSV using Demux 1.2 row names (`duplex_bases`,
    `ambiguous_duplex_bases`, percentages).
- **Headers** are written as read. There is no provenance tag on reads.
- **Threads:** `-t N` processes ordered chunks with rayon and uses
  multi-threaded gzip. Output order equals input order.
- **`stats`** counts tiers, ambiguous bases and YC classes on any FASTQ,
  including real Demux 1.2 output.
- **`compare`** matches records by read name, ignoring the `:<bitflag>|<sid>`
  suffix Demux adds, and diffs sequence, YC, `&` and `9` positions.

### 4.3 Code

Written:

- `src/yc.rs`: the YC parser, copied from `sbx-aln-polisher/src/yc.rs`
  (same author, 0BSD), plus a writer.
- `src/array.rs`: the R1/R2 alignment array rebuilt from YC.
- `src/smear.rs`: the group and mark passes and the new qualities.
- `src/fastq.rs`: FASTQ reading and writing that keeps the header.
- `src/compare.rs`: per-read and per-base comparison of two FASTQs.
- `src/synth.rs` and `src/bundle.rs`: raw duplex reads for the oracle. SIDs
  are read at runtime from an XOOS adapter bundle (zip or folder); nothing
  from XOOS is committed. The builder is a dev binary
  (`examples/synth_raw.rs`), not a subcommand.

Still to write: `src/cli.rs`, `src/stats.rs`, `src/report.rs`.

## 5. Oracle

The tests check the smear against real Demux 1.2.0 output for the same
reads:

1. **Data.** `scripts/fetch_test_slices.sh` copies the first 100k records of
   the 2 Gb rep 1 subsamples of 50918402C and 50918124F from Acacia into
   local `data/`, next to the HG002 fixture. The subsamples were taken after
   host removal and hold no human reads.
2. **Runs.** `examples/synth_raw.rs` synthesises raw reads from consensus
   and YC (section 2.5) and `scripts/oracle/run_demux.sh` runs them through
   the Demux 1.2.0 container (Docker or Apptainer, linux/amd64). Output goes
   to `data/oracle/<input>/`.

## 6. Tests

- **Unit, in CI, synthetic only:**
  - YC parse/write round trip, and expansion equals the read length.
  - R1/R2 rebuilt from YC reproduce the consensus.
  - The appendix examples, compared with the 1.2 oracle rather than the
    appendix text.
  - One strict-mode error per reason.
  - Quality-override mapping.
- **Property, with proptest:**
  - Only concordant `H` becomes `9`; `&` and `7` are unchanged.
  - The simplex tail is never smeared.
  - A read without strand indels is unchanged.
  - A `--lenient` run on its own output leaves qualities unchanged.
- **Local data, skipped without `SBX_SMEARER_TESTDATA`:**
  - HG002 passes strict mode.
  - On the slices, bases below Q30 agree with the stored 1.2 output for
    more than 99.8% of bases.
- **Acceptance:** `sbx-smearer compare converted.fq demux12.fq` gives the
  per-read agreement. Runtime is timed on one full library (about 140 M
  reads, `-t 8`).
- **CI:** `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings`,
  `cargo test --release`.
