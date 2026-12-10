# sbx-smearer

Gives SBX-D reads from Demux before 1.2 the ambiguous-indel quality that
XOOS Demux 1.2 writes.

Demux 1.2.0 (XOOS 1.2, November 2026) added `--ambiguous-topology-quality-mode`,
on by default as `smear`. After aligning R1 against R2, Demux finds every
position a strand indel could occupy without changing the consensus and gives
the concordant bases there a fourth quality, `9` (Q24), instead of `H` (Q39).
Reads from Demux before 1.2 carry only `H`, `&` (Q5) and `7` (Q22).

sbx-smearer rebuilds the R1/R2 alignment of each read from its consensus
sequence and `YC` tag, runs the same smear and turns the marked `H` bases into
`9`. Sequence, `YC`, `&` and `7` are written as read.

Status: the YC parser and the smear are done; the CLI isn't written yet.
[SCOPING.md](SCOPING.md) covers what Demux 1.2 does and the design. Work
packages are GitHub issues labelled `scoping`.

## Sources

- Demux 1.2.0 changelog:
  [`demux/CHANGELOG.md`](https://github.com/Roche-AXELIOS/XOOS/blob/main/demux/CHANGELOG.md)
- The option and its modes (`none`, `smear`, `smear-override`):
  [`demux/docs/usage-duplex.md`](https://github.com/Roche-AXELIOS/XOOS/blob/main/demux/docs/usage-duplex.md)
- The smearing procedure, with worked examples:
  [`demux/docs/appendix.md#indel-smearing`](https://github.com/Roche-AXELIOS/XOOS/blob/main/demux/docs/appendix.md#indel-smearing)
- `YC` tag grammar and the quality tiers: section 2 of
  [`sbx-aln-polisher/SCOPING.md`](https://github.com/nghiaagent/sbx-aln-polisher/blob/main/SCOPING.md)

## Build

```
cargo build --release
```

## Licence

0BSD. XOOS is under the XOOS Public License, which does not cover this
repository; check it before copying any XOOS code here.
