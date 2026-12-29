# sbx-smearer

Read the Roche SBX docs: [Interpreting SBX-D reads](https://roche-axelios.gitbook.io/xoos/tutorials/interpreting-sbx-reads/interpreting-sbx-d-reads) & [Appendix: Indel smearing](https://roche-axelios.gitbook.io/xoos/analysis-tools/Demux/appendix#indel-smearing) before proceeding!

In SBX-D reads processed using [XOOS Demux](https://github.com/Roche-AXELIOS/XOOS/tree/main/Demux); a discordant, potentially false indel base can occupy multiple positions in a pairwise alignment between R1 and R2. Before XOOS Demux 1.2, of these positions, one position (generally the right-most, 3' base) is marked as Q5; whereas the remaining positions are marked Q39. In XOOS Demux 1.2, the remaining positions are also marked Q24 (via "indel smearing") to reflect this ambiguity.

sbx-smearer aims to perform a similar procedure on intramolecular consensus reads from XOOS Demux < 1.2. It rebuilds the R1/R2 alignment of each read from the consensus sequence and R1/R2 deltas stored in the `YC` tag, then performs indel smearing. Only marked `H` (Q39) bases are turned into `9` (Q24).

sbx-smearer produces similar, but not the same output as XOOS Demux 1.2. This is because:  
- sbx-smearer uses consensus reads, which lacks adapter sequences that could assist with alignment.  
- R1/R2 pairwise alignment behaviour changed between XOOS Demux 1.1 and 1.2.  

## Program flowchart

```mermaid
%%{init: {"themeVariables": {"fontSize": "13px"}, "flowchart": {"nodeSpacing": 40, "rankSpacing": 40}}}%%
flowchart TD
    IN[/"FASTQ record"/] --> PARSE["Parse YC tag"]
    PARSE --> ALN["Rebuild R1/R2 alignment"]
    ALN --> CHECK["Check qualities are Q22, Q39 or Q5"]
    CHECK --> G
    subgraph SMEAR["Indel smearing, duplex segment only"]
        G["Grouping pass:<br/>move each indel block left while the consensus stays the same"]
        G --> M["Marking pass:<br/>move the blocks back right, mark every position a swap touches"]
    end
    M --> Q["Marked Q39 bases → Q24"]
    Q --> OUT[/"FASTQ record with new qualities"/]
    PARSE & ALN & CHECK -->|fails| BAD["Reject read<br/>(SmearError)"]
    BAD --> LEN["Default: stop the run<br/>--lenient: write the read unchanged"]
    Q --> REP["OUT.summary.json: read and base counts"]
```

| Module | Key items | Role |
|---|---|---|
| `src/fastq.rs` | `Record::open`, `Record::yc`, `Record::write_to` | Reads FASTQ (plain, gzip or stdin), finds the YC tag, writes records back |
| `src/yc.rs` | `Yc::parse`, `letter_base_type` | Parses a YC tag into overhangs and duplex tokens |
| `src/alignment.rs` | `Alignment::from_read`, `Alignment::to_strands` | Rebuilds R1/R2 alignment, rebuilds R1/R2 reads |
| `src/smear.rs` | `Record::smear`, `Alignment::ambiguity_mask`, `QualityScores` | Checks qualities, smear indels, writes new qualities |
| `src/summary.rs` | `Summary::add`, `Summary::write_to` | Counts smeared and rejected reads, writes the summary JSON |
| `src/main.rs` | `Args`, `run`, `Output` | CLI program |

## CLAUDE ZONE 🤖

Status: the library and the command-line program are written.
[SCOPING.md](SCOPING.md) has the design, and work packages are GitHub issues
labelled `scoping`.

### Example: one HG002 read

This is an example from a 179 bp read from Roche's public HG002 SBX-D data. 
Qualities values: `7` Q22, `H` Q39, `&` Q5, `9` Q24.

**1. Rebuild the alignment.** The YC tag holds 34 simplex tail bases, a
mismatch (`E`), and one indel (`P`, a `C` in R1 only).

```rust
let record = Record::open(Path::new("data/HG002_sbx.fastq.gz"))
    .unwrap()
    .map(Result::unwrap)
    .find(|record| record.name().contains(":4343:0005pA:"))
    .unwrap();
let yc = Yc::parse(record.yc().unwrap()).unwrap();
let alignment = Alignment::from_read(&record.seq, &yc).unwrap();
println!("{:?}", record.yc());
println!("{}", String::from_utf8_lossy(&record.seq[142..149]));
println!("{:?}", &alignment.duplex[108..115]);
```

```text
Some("34+56E55P32+")
TACCCTT
[Match, Match, Match, Match, R1Only(67), Match, Match]
```

**2. Mark potential positions for an indel.** The `C` could be at base 144, 145,
 or 146 without changing the consensus. The grouping pass moves it left to 144,
where the `A` at 143 stops it. The marking pass moves it back right and marks
every base it crosses.

```rust
let mask = alignment.ambiguity_mask(&record.seq);
let marked: Vec<usize> = (0..mask.len()).filter(|&pos| mask[pos]).collect();
println!("{marked:?}");
```

```text
[144, 145, 146]
```

**3. Smear qualities.** Bases 144 and 145 are concordant, so they drop
from Q39 to Q24. Base 146 is the indel; it is discordant and keeps Q5. The
header, sequence and YC tag are unchanged.

```rust
let mut smeared = record.clone();
let ambiguous_bases = smeared.smear(QualityScores::DEMUX).unwrap();
println!("{ambiguous_bases}");
println!("{}", String::from_utf8_lossy(&record.qual[142..149]));
println!("{}", String::from_utf8_lossy(&smeared.qual[142..149]));
```

```text
2
HHHH&HH
HH99&HH
```

## Usage

```
sbx-smearer reads.fastq.gz -o smeared.fastq.gz -t 6
```

- The input is a FASTQ with SBX-D `YC` tag in each header.
- The output goes to stdout, or to output file `-o OUT`, which is gzipped if
  its name ends in `.gz`.
- By default the run stops at the first rejected read. `--lenient` writes
  rejected reads unchanged.
- `-o OUT` also writes the counts of smeared and rejected reads as JSON to
  `OUT.summary.json`.
- `-t N` smears and compresses on N worker threads, at maximum 32. Two
  additional threads are allocated by default for FASTQ reading and writing.
  At higher worker counts, processing is bottlenecked by FASTQ read/write.
  - About `-t 4` is enough for plain output and about `-t 6` for `.gz`.
- `sbx-smearer --help` lists every option.

## Build

```
cargo build --release
```

Or install straight from GitHub:

```
cargo install --git https://github.com/nghiaagent/sbx-smearer
```

## Container

The `Dockerfile` builds a `linux/amd64` image that holds only `sbx-smearer`,
plus the `bash` and `ps` that Nextflow needs. It fetches the source from GitHub
at the commit in `SBX_SMEARER_REF`, so the build needs no local files. The
default is a pushed commit; bump it when the tool changes.

Released versions are published to the GitHub Container Registry by the
`Publish image` workflow, which runs when a version tag such as `0.2.0` is pushed:

```
docker pull ghcr.io/nghiaagent/sbx-smearer:0.1.0
```

To build and test it locally, pass the commit to build:

```
docker build --platform linux/amd64 --build-arg SBX_SMEARER_REF=<sha> \
  -t sbx-smearer:dev .
docker run --rm sbx-smearer:dev sbx-smearer --help
```

To build it with [Seqera Wave](https://seqera.io/wave/) instead, run the Wave
CLI with an empty context directory. The CLI has no `--build-arg` option, so
the commit comes from the `Dockerfile` default. The command prints the image
URL:

```
wave -f Dockerfile --context "$(mktemp -d)" --platform linux/amd64 --await
```

## Licence

MIT; see [LICENSE](LICENSE).