# sbx-smearer

Read the Roche SBX docs: [Interpreting SBX-D reads](https://roche-axelios.gitbook.io/xoos/tutorials/interpreting-sbx-reads/interpreting-sbx-d-reads) & [Appendix: Indel smearing](https://roche-axelios.gitbook.io/xoos/analysis-tools/demux/appendix#indel-smearing) before proceeding!

In SBX-D reads processed using [XOOS demux](https://github.com/Roche-AXELIOS/XOOS/tree/main/demux); a discordant, potentially false indel base can occupy multiple positions in a pairwise alignment between R1 and R2. Before XOOS demux 1.2, of these positions, one position (generally the right-most, 3' base) is marked as Q5; whereas the remaining positions are marked Q39. In XOOS demux 1.2, the remaining positions are also marked Q24 (via "indel smearing") to reflect this ambiguity.

sbx-smearer aims to perform a similar procedure on intramolecular consensus reads from XOOS demux < 1.2. It rebuilds the R1/R2 alignment of each read from the consensus sequence and R1/R2 deltas stored in the `YC` tag, then performs indel smearing. Only marked `H` (Q39) bases are turned into `9` (Q24).

sbx-smearer produces similar, but not the same output as XOOS demux 1.2. This is because:  
- sbx-smearer uses consensus reads, which lacks adapter sequences that could assist with alignment.  
- R1/R2 pairwise alignment behaviour changed between XOOS demux 1.1 and 1.2.  

## CLAUDE ZONE 🤖

Status: the YC parser and the smear are done; the CLI isn't written yet.
[SCOPING.md](SCOPING.md) covers what Demux 1.2 does and the design. Work
packages are GitHub issues labelled `scoping`.

## Build

```
cargo build --release
```

## Licence

0BSD. XOOS is under the XOOS Public License, which does not cover this
repository; check it before copying any XOOS code here.
