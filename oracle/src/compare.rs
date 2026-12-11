//! Read-by-read comparison of two FASTQs of the same reads, for example our
//! conversion against real Demux 1.2 output.

use std::collections::BTreeMap;

use sbx_smearer::fastq::Record;

/// Matching key for a read name. Demux appends `:<bitflag>|<sid>` to the
/// names it reads, and our reads already end in one such suffix, so every
/// trailing `:<digits>|<digits>` is stripped.
pub fn key(name: &str) -> &str {
    let mut k = name;
    while let Some((head, tail)) = k.rsplit_once(':') {
        let ok = tail
            .split_once('|')
            .is_some_and(|(a, b)| is_digits(a) && is_digits(b));
        if !ok {
            break;
        }
        k = head;
    }
    k
}

fn is_digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit())
}

/// How two versions of one read differ, from least to most.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Diff {
    Identical,
    /// Same sequence and YC; qualities differ only by concordant bases
    /// in A that are ambiguous duplex bases in B.
    OnlyAmbiguousAdded,
    /// Same sequence and YC; other quality differences.
    QualityOther,
    /// Same sequence, different YC (discordant bases moved).
    YcChanged,
    /// Different sequence or length.
    Sequence,
}

impl Diff {
    pub fn label(&self) -> &'static str {
        match self {
            Diff::Identical => "identical",
            Diff::OnlyAmbiguousAdded => "only_ambiguous_added",
            Diff::QualityOther => "quality_other",
            Diff::YcChanged => "yc_changed",
            Diff::Sequence => "sequence",
        }
    }
}

/// Compare record `a` against record `b`. `concordant` and `ambiguous` are
/// the concordant and ambiguous duplex quality scores.
pub fn classify(a: &Record, b: &Record, concordant: u8, ambiguous: u8) -> Diff {
    if a.seq != b.seq {
        return Diff::Sequence;
    }
    if a.yc() != b.yc() {
        return Diff::YcChanged;
    }
    if a.qual == b.qual {
        return Diff::Identical;
    }
    let only_added = a
        .qual
        .iter()
        .zip(&b.qual)
        .all(|(&x, &y)| x == y || (x == concordant && y == ambiguous));
    if only_added {
        Diff::OnlyAmbiguousAdded
    } else {
        Diff::QualityOther
    }
}

/// Per-base agreement over reads with the same sequence. "Low" means
/// below a quality floor (Q30 in the pipeline), which decides whether a
/// caller sees the base at all.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Bases {
    pub total: usize,
    pub same_quality: usize,
    pub low_both: usize,
    pub low_only_a: usize,
    pub low_only_b: usize,
}

impl Bases {
    /// Add one pair of quality strings of equal length. `floor` is the
    /// lowest phred+33 character that counts as not low.
    pub fn add(&mut self, a: &[u8], b: &[u8], floor: u8) {
        for (&x, &y) in a.iter().zip(b) {
            self.total += 1;
            self.same_quality += usize::from(x == y);
            match (x < floor, y < floor) {
                (true, true) => self.low_both += 1,
                (true, false) => self.low_only_a += 1,
                (false, true) => self.low_only_b += 1,
                (false, false) => {}
            }
        }
    }
}

/// Counts over a whole pair of files.
#[derive(Debug, Clone, Default)]
pub struct Tally {
    pub by_diff: BTreeMap<Diff, usize>,
    pub only_in_a: usize,
    pub only_in_b: usize,
    pub bases: Bases,
}

impl Tally {
    pub fn add(&mut self, d: Diff) {
        *self.by_diff.entry(d).or_default() += 1;
    }

    pub fn matched(&self) -> usize {
        self.by_diff.values().sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(header: &str, seq: &str, qual: &str) -> Record {
        Record {
            header: header.into(),
            seq: seq.into(),
            qual: qual.into(),
        }
    }

    #[test]
    fn key_strips_demux_suffixes() {
        assert_eq!(key("a:b:2PlU0g:15|5:12|1"), "a:b:2PlU0g");
        assert_eq!(key("a:b:2PlU0g:15|5"), "a:b:2PlU0g");
        assert_eq!(key("plain"), "plain");
        assert_eq!(key("x:1|a"), "x:1|a");
    }

    #[test]
    fn counts_bases_against_a_floor() {
        let mut b = Bases::default();
        b.add(b"HH9&7", b"H99H7", b'?');
        assert_eq!(
            b,
            Bases {
                total: 5,
                same_quality: 3,
                low_both: 2,
                low_only_a: 1,
                low_only_b: 1,
            }
        );
    }

    #[test]
    fn classifies() {
        let a = rec("r YC:Z:+4+", "ACGT", "HHHH");
        let c = |h: &str, s: &str, q: &str| classify(&a, &rec(h, s, q), b'H', b'9');
        assert_eq!(c("r YC:Z:+4+", "ACGT", "HHHH"), Diff::Identical);
        assert_eq!(c("r YC:Z:+4+", "ACGT", "H99H"), Diff::OnlyAmbiguousAdded);
        assert_eq!(c("r YC:Z:+4+", "ACGT", "H&HH"), Diff::QualityOther);
        assert_eq!(c("r YC:Z:+1Q2+", "ACGT", "H&HH"), Diff::YcChanged);
        assert_eq!(c("r YC:Z:+3+", "ACG", "HHH"), Diff::Sequence);
    }
}
