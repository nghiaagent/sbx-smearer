# sbx-smearer

Adds the XOOS Demux 1.2 ambiguous-indel quality tier to Roche SBX-D reads
that were demultiplexed with an older Demux.

Demux 1.2.0 (XOOS 1.2, November 2026) added `--ambiguous-topology-quality-mode`,
on by default as `smear`. After aligning R1 against R2, Demux works out every
position a strand indel could occupy without changing the consensus and gives
the concordant bases in that span a fourth quality, `9` (Q24), instead of `H`
(Q39). Reads from Demux before 1.2 carry only `H`, `&` (Q5) and `7` (Q22), so
they can't be compared directly with 1.2 output or fed to tools that expect
the fourth tier. The aim is to rebuild that mask for older reads from the
consensus sequence and the `YC` tag and rewrite their qualities to match 1.2.
Sequence, `YC` and the `&` and `7` bases are left as they are.

Status: the YC core and the smear exist; the CLI does not yet. Read
[SCOPING.md](SCOPING.md) for what Demux 1.2 does and the design. Work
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
