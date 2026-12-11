//! Synthetic raw SBX-D duplex reads: the read a sequencer would have produced
//! before Demux, rebuilt from a consensus read and its YC tag, so it can be
//! run through real Demux versions as a test oracle (README.md).
//!
//! Layout, from the SBX-D design string of the Demux 1.2 adapter bundle:
//!
//! ```text
//! CAACAAT GCACCTGACGTACGCT <R1> A <SID> ATGTATG <rc SID> T <rc R2> AGCGTACGTCAGGTGC [TGAAGAGC]
//! ```
//!
//! R2 is sequenced after the hairpin, back towards the start of the insert.
//! When the consensus starts with an R1 simplex tail, R2 stopped
//! before reaching the insert start, so the raw read ends inside R2 and
//! carries no end adapter.

use sbx_smearer::alignment::Alignment;
use sbx_smearer::yc::Strand;

pub const RUNWAY: &[u8] = b"CAACAAT";
pub const START_ADAPTER: &[u8] = b"GCACCTGACGTACGCT";
pub const LOOP: &[u8] = b"ATGTATG";
pub const END_ADAPTER: &[u8] = b"AGCGTACGTCAGGTGC";
pub const TRAILER: &[u8] = b"TGAAGAGC";

#[derive(Debug, Clone, Copy, Default)]
pub struct Options {
    /// Append the trailing `TGAAGAGC` after the end adapter on full reads.
    pub trailer: bool,
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// True when R2 was sequenced all the way back to the start of the insert.
pub fn r2_reaches_start(aln: &Alignment) -> bool {
    aln.left.len == 0 || aln.left.strand == Strand::R2
}

/// Build the raw duplex read for a consensus read.
pub fn raw_read(seq: &[u8], aln: &Alignment, sid: &[u8], opts: Options) -> Vec<u8> {
    let (r1, r2) = aln.to_strands(seq);
    let mut out = Vec::with_capacity(r1.len() + r2.len() + 100);
    out.extend_from_slice(RUNWAY);
    out.extend_from_slice(START_ADAPTER);
    out.extend_from_slice(&r1);
    out.push(b'A');
    out.extend_from_slice(sid);
    out.extend_from_slice(LOOP);
    out.extend_from_slice(&revcomp(sid));
    out.push(b'T');
    out.extend_from_slice(&revcomp(&r2));
    if r2_reaches_start(aln) {
        out.extend_from_slice(END_ADAPTER);
        if opts.trailer {
            out.extend_from_slice(TRAILER);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use sbx_smearer::yc::Yc;

    fn aln(seq: &str, tag: &str) -> Alignment {
        Alignment::from_read(seq.as_bytes(), &Yc::parse(tag).unwrap()).unwrap()
    }

    #[test]
    fn full_read_layout() {
        let seq = b"CAACTACC";
        let a = aln("CAACTACC", "+2L1ZLQ1+");
        let raw = raw_read(seq, &a, b"TGCATGCATGCA", Options { trailer: true });
        let expect = [
            &b"CAACAATGCACCTGACGTACGCT"[..],
            b"CACC", // R1
            b"A",
            b"TGCATGCATGCA",
            b"ATGTATG",
            b"TGCATGCATGCA",
            b"T",
            b"GGTAGTTG", // rc of R2 CAACTACC
            b"AGCGTACGTCAGGTGC",
            b"TGAAGAGC",
        ]
        .concat();
        assert_eq!(raw, expect);
    }

    #[test]
    fn partial_read_has_no_end_adapter() {
        let a = aln("GGGACGT", "3+4+");
        let raw = raw_read(b"GGGACGT", &a, b"ACGTACGTACGT", Options { trailer: true });
        assert!(!r2_reaches_start(&a));
        // The T before the insert, then rc of R2 (ACGT), and nothing after.
        assert!(raw.ends_with(b"TACGT"));
    }
}
