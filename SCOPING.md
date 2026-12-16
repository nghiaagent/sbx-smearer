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
```

- **Input and output**, seqtk-style:
  - One input per run: a path, or `-`/nothing for stdin.
  - FASTQ goes to stdout unless `-o` is given.
  - Compressed input (gzip, bzip2, xz, zstd) is detected from its first
    bytes. Gzip input is decompressed on one thread, by zlib-rs.
  - Output is gzipped when `-o` ends in `.gz`. Stdout is never compressed.
    The gzip is written as BGZF blocks, as bgzip writes it, which gzip
    tools read as ordinary gzip. The blocks are compressed at a fixed
    level 1 (libdeflate, through noodles-bgzf), which takes 0.38 of the
    time of level 6 for a file about 7% larger: the file goes straight into
    mapping, so the time matters more than the size.
  - When `-o OUT` names a regular file, new or existing, the run also
    writes its summary, the JSON with the read and base counts, to
    `OUT.summary.json`: `-o smeared.fastq.gz` gives
    `smeared.fastq.gz.summary.json`. The name can't be chosen, so the
    summary can't be pointed at the input or the output by mistake; and it
    exists only next to `OUT`, so a run that pipes its reads to stdout
    leaves no file behind.
  - `OUT` and `OUT.summary.json` appear only when the run succeeds. Each is
    written to a temp file next to its final name (`OUT.xxxxxx.tmp`) and
    renamed at the end. The summary is written before `OUT` is renamed, so
    a summary that can't be written leaves neither file. Both temp files
    are created before any read is smeared, so a path that can't be
    written stops the run at once. A run killed by a signal leaves its temp
    files behind.
  - A device, a named pipe or any path under `/dev` (`/dev/null`,
    `/dev/stdout`, `>(cmd)`) has no temp file and no summary: it is written
    directly, and a failed run leaves whatever had reached it.
  - An existing `OUT` keeps its permissions. An `OUT` that is a symlink to a
    file is replaced by a regular file, and the file it pointed to is left
    as it was.
  - Messages go to stderr and call the streams `stdin` and `stdout`. The
    summary names a stdin input `stdin` as well.
  - Several files go through xargs or GNU parallel, not a directory mode.
- **Strict by default.** A read that fails a check is a rejected read. The
  run stops at the first one, prints its name and the reject reason, and
  exits 1. The reject reasons, with their keys in the summary:
  - `yc_missing`: a missing YC
  - `yc_unparsable`: a YC that doesn't parse
  - `yc_length_mismatch`: a YC expansion that doesn't match the read length
  - `yc_base_mismatch`: a discordant base that is neither of the bases its
    YC letter gives
  - `already_smeared`: a `9` (Q24): the read has already been smeared, for
    example `read already has base qualities for ambiguous duplex bases (Q24
    at base 41)`
  - `quality_mismatch`: any other quality that isn't the one Demux before
    1.2 writes for its base type

  `--lenient` writes rejected reads unchanged and counts them. A FASTQ that
  doesn't parse stops the run in either mode. Demux 1.2 run with
  `--ambiguous-topology-quality-mode none` writes no `9`s, so its reads pass
  this check and are smeared as if they came from an older Demux.
- **Quality scores.** `--output-quality-scores` sets the four quality scores
  written, in the order of Demux 1.2's `--quality-score-overrides`: simplex
  tail, concordant, discordant, ambiguous duplex (default `7H&9`). Every base
  is rewritten from its base type, so all four change, not only Q24. The input
  is always checked against Demux's defaults (Q22 `7`, Q39 `H`, Q5 `&`, with
  `9` meaning already smeared); reads written with other quality scores are
  rejected. All the reads checked so far use the defaults. With `--lenient`,
  rejected reads keep the quality scores they came with.
- **Summary.** `OUT.summary.json` is one JSON object: the version, the input
  and output names, the options, `total_reads`, `smeared_reads`,
  `rejected_reads`, `rejected_by_reason` (a count per reject reason),
  `total_bases` and `ambiguous_duplex_bases`. It has no runtime, so the same
  input and options always give the same file. Every successful run also
  prints the read counts as one line on stderr, with or without a summary
  file. Base counts by type and a per-read listing of changed qualities are
  left to other tools (samtools, or a comparison of the two FASTQs).
- **Exit codes:** 0 for success, 1 for a rejected read or any other failure,
  2 for bad arguments.
- **Headers** are written as read. There is no provenance tag on reads.
- **Threads:** one thread reads chunks of 10,000 reads, N workers smear
  them, and the main thread writes them, so the three steps overlap.
  pariter runs the reader thread and the ordered workers; with rayon's
  ordered collect, reading and smearing took turns.
  - Each worker smears a whole chunk, formats it as FASTQ and, for `.gz`
    output, compresses it into BGZF blocks of its own.
  - `-t N` sets the number of workers and must be at least 1. Reading and
    writing use 2 more threads, so a job should ask for N + 2 CPUs; `-t 1`,
    the default, runs 3 threads.
  - Each of the two queues, chunks read and chunks being smeared, holds 32
    chunks. A worker beyond 32 would never get a chunk, so `-t` above 32
    runs 32 workers and prints this warning:
    `sbx-smearer: -t N: only 32 workers are used`.
  - The main thread writes the chunks in input order, so output order
    equals input order. Each chunk is compressed on its own, so its bytes
    depend only on its reads: every N writes the same bytes, and a `.gz`
    output holds the same reads as one from earlier versions, but not the
    same bytes.
  - Plain output stops gaining at about `-t 4` and `.gz` at about `-t 6`:
    past that, the one reader thread is the limit.
  - The allocator is mimalloc, compiled into every build. The reader
    allocates every read and the workers free it, and with glibc malloc on
    Linux those threads queued on one lock.
  - When a run fails (a rejected read in strict mode, a read that doesn't
    parse, an output that can't be written), a stop flag ends the reader
    after the chunk it is reading, and the workers finish the chunks
    already queued. The error still names the first failing read in input
    order.
  - Up to 65 chunks are held at once, so peak memory is about 0.3 to
    0.7 GB, highest when few workers leave the queues full.
  - On a slow input stream, the first output appears only after 32 chunks
    have been read.
  - The reader checks the stop flag only between chunks, so a failed run on
    a stdin that stalls waits until more data arrives or the pipe closes.

### 4.3 Code

Written:

- `src/yc.rs`: the YC parser.
- `src/alignment.rs`: the R1/R2 pairwise alignment rebuilt from YC.
- `src/smear.rs`: the group and mark passes and the new qualities.
- `src/fastq.rs`: FASTQ reading and writing that keeps the header.
- `src/summary.rs`: the run summary.
- `src/main.rs`: the command-line program.

## 5. Tests

- **Unit, in CI, synthetic only:**
  - YC parsing of known tags, and expansion equals the read length.
  - R1/R2 rebuilt from YC reproduce the consensus.
  - The appendix examples, with expected values from real Demux 1.2 runs
    rather than the appendix text.
  - One rejected read per reject reason.
  - `--output-quality-scores` parsing.
  - The counts the summary adds per read, and its JSON text and key order.
- **Property, with proptest:**
  - Only concordant `H` becomes `9`; `&` and `7` are unchanged.
  - The simplex tail is never smeared.
  - A read without indels is unchanged.
- **Program, in CI, synthetic only.** `tests/cli.rs` runs the built program:
  - Successful runs: plain and `.gz` output, stdin to stdout, `--lenient`,
    `--output-quality-scores`.
  - Failed runs: one per reject reason, a FASTQ that doesn't parse (strict
    and lenient), a missing input and a truncated gzip input. Each leaves
    no output file, no summary and no temp file.
  - The summary next to `OUT`, for a file input and for stdin; a run to
    stdout writes no summary file.
  - A `--lenient` run on its own output writes the same bytes again.
  - Outputs that aren't new regular files: `/dev/stdout`, a symlink, an
    existing file with its own permissions and, on Linux, a full device.
  - `-t` 1, 2 and 8 write the same bytes, plain and gzipped, and a `.gz`
    output has one end-of-file block, at its end. A `-t` above 32 warns;
    `-t 0` exits 2.
  - `-t 4` on more reads than one chunk: a strict run with rejected reads
    in the second and third chunks names the first of them, and a lenient
    run with a rejected read in the second chunk writes that read and stops
    at a read in the third that doesn't parse.
  - A stdin that stays open and keeps sending reads: a failed run still
    exits, for a rejected read and for a closed stdout.
- **Local data, skipped when the file is absent:**
  - HG002 passes strict mode with the expected counts.
- **Runtime** is timed on 500,000 reads at `-t` 1 to 14 on a Linux node
  with 16 hardware threads, and on 11,775,023 reads (3.0 Gb) on a laptop.
  On the laptop, a `.gz` output took 8.8 s and a plain one 8.1 s at
  `-t 6`, and a failed run exited within 0.9 s at every `-t` tried.
- **CI:** `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings`,
  `cargo test --release`.
