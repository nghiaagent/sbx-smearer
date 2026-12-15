# sbx-smearer oracle

**Frozen 2026-12-15.** Last checked against sbx-smearer `8a59ece` (PR #15):
below-Q30 agreement 0.99920 and 0.99924 on the two 100k-read slices, 0.99906
on HG002. It is not updated for later sbx-smearer changes. Revive it if the
smear passes change (pass order, `--strand-index`, `smear-override`) or a new
Demux version changes its smear; expect to fix it against the newer API
first.

Checks the smear in sbx-smearer against real XOOS Demux 1.2.0 output for the
same reads. It is a separate crate that depends on sbx-smearer by path
(`..`), so it builds only next to the program.

## How it works

1. `synth_raw` rebuilds the raw SBX-D read a sequencer would have produced
   from each consensus read and its YC tag, plus a sample sheet.
2. `scripts/run_demux.sh` runs those reads through a Demux container
   (Docker or Apptainer, linux/amd64).
3. `tests/agreement.rs` smears the consensus reads and compares, read by
   read, which bases fall below Q30 in the smear and in Demux 1.2.

```
cargo run --release --bin synth_raw -- BUNDLE IN.fastq.gz data/oracle/NAME/raw
scripts/run_demux.sh 1.2.0 data/oracle/NAME/raw.fastq \
    data/oracle/NAME/raw.sample_sheet.csv data/oracle/NAME/demux-1.2.0
SBX_SMEARER_TESTDATA=data cargo test --release
```

`BUNDLE` is the adapter bundle from a Demux container
(`/resources/adapter-design-bundle.zip`) or an unpacked copy. Test data and
the bundle stay out of git. The test reads `NAME.fastq.gz` and
`oracle/NAME/demux-1.2.0/` under `SBX_SMEARER_TESTDATA`, and passes with a
note when there are none.

## Raw reads and the containers

SBX-D raw read (`resources/adapter-design-bundle/adapter-config.json5`):

```
CAACAAT GCACCTGACGTACGCT <R1> A <SID> ATGTATG <revcomp SID> T <R2> AGCGTACGTCAGGTGC [TGAAGAGC]
```

SIDs are 12-mers in the bundle's `sids/hpsid.fa`. The read name ends in
`|N`, the HPSID index.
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
