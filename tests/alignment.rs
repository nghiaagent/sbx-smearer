//! Tests for the R1/R2 pairwise alignment in `src/alignment.rs`.
//!
//! The tests follow the order of `src/alignment.rs`: [`Alignment::from_read`],
//! [`Alignment::duplex_range`], then [`Alignment::to_strands`]. A property test
//! over random reads comes last.

use std::ops::Range;

use proptest::collection::vec;
use proptest::prelude::*;
use sbx_smearer::alignment::Alignment;
use sbx_smearer::alignment::Op::*;
use sbx_smearer::yc::Strand::{R1, R2};
use sbx_smearer::yc::{BaseType, Overhang, Strand, Yc, YcError, letter_base_type};

// Alignment::from_read

/// Checks that each known read and YC tag build their expected [`Alignment`].
#[test]
fn aligned_reads_match_expected() {
    let cases = alignment_cases();
    // Build the alignment of each intramolecular consensus read.
    let aligned: Vec<Alignment> = cases
        .iter()
        .map(|&(seq, tag, _)| from_read(seq, tag).unwrap())
        .collect();
    // Built alignments should match the expected ones.
    let expected: Vec<Alignment> = cases
        .into_iter()
        .map(|(_, _, alignment)| alignment)
        .collect();
    assert_eq!(aligned, expected);
}

/// Returns known reads and YC tags with the [`Alignment`] each should build.
fn alignment_cases() -> Vec<(&'static str, &'static str, Alignment)> {
    vec![
        // Demux appendix, "grouping indel blocks":
        // R1 CA-C---C, R2 CAACTACC.
        (
            "CAACTACC",
            "+2L1ZLQ1+",
            Alignment {
                left: overhang(0, R1),
                duplex: vec![
                    Match,
                    Match,
                    R2Only(b'A'),
                    Match,
                    R2Only(b'T'),
                    R2Only(b'A'),
                    R2Only(b'C'),
                    Match,
                ],
                right: overhang(0, R1),
            },
        ),
        // Demux appendix, "repeat and mismatch contexts":
        // R1 ATATACTT-G, R2 ATG--CTTTG.
        (
            "ATATACTTTG",
            "+2RXI3Z1+",
            Alignment {
                left: overhang(0, R1),
                duplex: vec![
                    Match,
                    Match,
                    Mismatch { r1: b'A', r2: b'G' },
                    R1Only(b'T'),
                    R1Only(b'A'),
                    Match,
                    Match,
                    Match,
                    R2Only(b'T'),
                    Match,
                ],
                right: overhang(0, R1),
            },
        ),
        // Synthetic reads for additional cases.
        // The consensus base is the R2 base of a mismatch.
        (
            "CTC",
            "+1W1+",
            Alignment {
                left: overhang(0, R1),
                duplex: vec![Match, Mismatch { r1: b'A', r2: b'T' }, Match],
                right: overhang(0, R1),
            },
        ),
        // Left overhang from R2.
        (
            "GGGACGT",
            "3-4+",
            Alignment {
                left: overhang(3, R2),
                duplex: vec![Match, Match, Match, Match],
                right: overhang(0, R1),
            },
        ),
        // Right overhang from R2.
        (
            "ACGTGGG",
            "+4-3",
            Alignment {
                left: overhang(0, R1),
                duplex: vec![Match, Match, Match, Match],
                right: overhang(3, R2),
            },
        ),
        // No duplex bases.
        (
            "AAAAA",
            "5++",
            Alignment {
                left: overhang(5, R1),
                duplex: vec![],
                right: overhang(0, R1),
            },
        ),
        (
            "G",
            "--1",
            Alignment {
                left: overhang(0, R2),
                duplex: vec![],
                right: overhang(1, R2),
            },
        ),
    ]
}

/// Returns an [`Overhang`] of `len` bases from `strand`.
fn overhang(len: usize, strand: Strand) -> Overhang {
    Overhang { len, strand }
}

/// Builds the alignment of a read from its sequence and YC tag.
fn from_read(seq: &str, tag: &str) -> Result<Alignment, YcError> {
    Alignment::from_read(seq.as_bytes(), &Yc::parse(tag).unwrap())
}

/// Checks that reads that don't fit their tag give the expected [`YcError`].
#[test]
fn rejects_bad_reads() {
    let cases = bad_read_cases();
    // Build the alignment of each read and keep its error.
    let errors: Vec<YcError> = cases
        .iter()
        .map(|&(seq, tag, _)| from_read(seq, tag).unwrap_err())
        .collect();
    // Errors should match the expected ones.
    let expected: Vec<YcError> = cases.into_iter().map(|(_, _, error)| error).collect();
    assert_eq!(errors, expected);
}

/// Returns reads that don't fit their YC tag, with the [`YcError`] each
/// should give.
fn bad_read_cases() -> Vec<(&'static str, &'static str, YcError)> {
    vec![
        // Z is R2 T while the consensus base is A.
        (
            "CAC",
            "+1Z1+",
            YcError::BaseMismatch {
                pos: 1,
                letter: b'Z',
                base: b'A',
            },
        ),
        // W is R1 A, R2 T while the consensus base is G.
        (
            "CGC",
            "+1W1+",
            YcError::BaseMismatch {
                pos: 1,
                letter: b'W',
                base: b'G',
            },
        ),
        // YC tag describes 8 bases while the consensus read has 4.
        (
            "ACGT",
            "+8+",
            YcError::LengthMismatch {
                expanded: 8,
                read: 4,
            },
        ),
        // Bases are compared as read: a lowercase `a` doesn't fit I (R1 A).
        (
            "CaC",
            "+1I1+",
            YcError::BaseMismatch {
                pos: 1,
                letter: b'I',
                base: b'a',
            },
        ),
    ]
}

// Alignment::duplex_range

/// Checks that the duplex range skips both overhangs.
#[test]
fn duplex_range_skips_overhangs() {
    let cases = duplex_range_cases();
    // Find the duplex range of each read.
    let ranges: Vec<Range<usize>> = cases
        .iter()
        .map(|&(seq, tag, _)| from_read(seq, tag).unwrap().duplex_range())
        .collect();
    // Duplex ranges should match the expected ones.
    let expected: Vec<Range<usize>> = cases.into_iter().map(|(_, _, range)| range).collect();
    assert_eq!(ranges, expected);
}

/// Returns reads and YC tags with the duplex range each should give.
fn duplex_range_cases() -> Vec<(&'static str, &'static str, Range<usize>)> {
    vec![
        ("GGGACGT", "3-4+", 3..7),
        ("ACGTGGG", "+4-3", 0..4),
        ("AAAAA", "5++", 5..5),
    ]
}

// Alignment::to_strands

/// Checks that R1 and R2 rebuilt from each read match the expected strands.
#[test]
fn strands_match_expected() {
    let cases = strand_cases();
    // Rebuild R1 and R2 from each read and YC tag.
    let rebuilt: Vec<(String, String)> = cases
        .iter()
        .map(|case| {
            let alignment = from_read(case.seq, case.tag).unwrap();
            let (r1_bytes, r2_bytes) = alignment.to_strands(case.seq.as_bytes());
            let r1 = String::from_utf8(r1_bytes).unwrap();
            let r2 = String::from_utf8(r2_bytes).unwrap();
            (r1, r2)
        })
        .collect();
    // Rebuilt R1 and R2 should match the expected ones.
    let expected: Vec<(String, String)> = cases
        .iter()
        .map(|case| (case.r1.to_string(), case.r2.to_string()))
        .collect();
    assert_eq!(rebuilt, expected);
}

/// A test read and YC tag with the R1 and R2 they should give back.
struct StrandCase {
    seq: &'static str,
    tag: &'static str,
    /// Expected R1, without gaps.
    r1: &'static str,
    /// Expected R2, without gaps.
    r2: &'static str,
}

/// Returns reads and YC tags with the R1 and R2 each should give back.
fn strand_cases() -> Vec<StrandCase> {
    vec![
        // Demux appendix, "grouping indel blocks":
        // R1 CA-C---C, R2 CAACTACC.
        StrandCase {
            seq: "CAACTACC",
            tag: "+2L1ZLQ1+",
            r1: "CACC",
            r2: "CAACTACC",
        },
        // Demux appendix, "repeat and mismatch contexts":
        // R1 ATATACTT-G, R2 ATG--CTTTG.
        StrandCase {
            seq: "ATATACTTTG",
            tag: "+2RXI3Z1+",
            r1: "ATATACTTG",
            r2: "ATGCTTTG",
        },
        // Synthetic reads for additional cases.
        // Left overhang from R1, then from R2.
        StrandCase {
            seq: "GGGACGT",
            tag: "3+4+",
            r1: "GGGACGT",
            r2: "ACGT",
        },
        StrandCase {
            seq: "GGGACGT",
            tag: "3-4+",
            r1: "ACGT",
            r2: "GGGACGT",
        },
        // Right overhang from R2.
        StrandCase {
            seq: "ACGTGGG",
            tag: "+4-3",
            r1: "ACGT",
            r2: "ACGTGGG",
        },
        // No duplex bases: one R2 base in the right overhang.
        StrandCase {
            seq: "G",
            tag: "--1",
            r1: "",
            r2: "G",
        },
    ]
}

// Random alignments

proptest! {
    /// Checks that a random read builds an alignment that covers every
    /// consensus base, and gives back the R1 and R2 it was built from.
    #[test]
    fn random_strands_match_expected(case in case_strategy()) {
        let yc = Yc::parse(&case.tag).unwrap();
        let alignment = Alignment::from_read(&case.seq, &yc).unwrap();
        // The alignment should cover every consensus base.
        let len = alignment.left.len + alignment.duplex.len() + alignment.right.len;
        prop_assert_eq!(len, case.seq.len());
        // Rebuilt R1 and R2 should match the ones the read was built from.
        let (r1, r2) = alignment.to_strands(&case.seq);
        prop_assert_eq!(r1, case.r1);
        prop_assert_eq!(r2, case.r2);
    }
}

/// One proptest case containing consensus, R1/R2 reads, and YC tag.
#[derive(Debug, Default)]
struct Case {
    seq: Vec<u8>,
    tag: String,
    r1: Vec<u8>,
    r2: Vec<u8>,
}

impl Case {
    /// Adds the bases of an overhang to the consensus read and to its strand.
    fn push_overhang(&mut self, overhang: &RandomOverhang) {
        self.seq.extend(&overhang.bases);
        match overhang.strand {
            R1 => self.r1.extend(&overhang.bases),
            R2 => self.r2.extend(&overhang.bases),
        }
    }
}

/// Strategy for a random read built from a left overhang, duplex columns, and a
/// right overhang. Duplex columns contain a consensus base and the R1/R2 bases.
///
/// The read is shaped like a real SBX-D read. Lengths and rates follow 10,000
/// reads of Roche's public HG002 SBX-D data. Shapes those reads never show (R2
/// or right overhangs, no duplex columns) are kept at low weight, because the
/// parser and the alignment still have to handle them.
fn case_strategy() -> impl Strategy<Value = Case> {
    (
        left_overhang_strategy(),
        duplex_strategy(),
        right_overhang_strategy(),
    )
        .prop_map(|(left, columns, right)| {
            let mut case = Case::default();
            // Left overhang: append bases, counts, and delimiter.
            case.push_overhang(&left);
            case.tag.push_str(&left.count());
            case.tag.push(left.delimiter());
            // Duplex: split the columns into runs of concordant bases and
            // single discordant columns, then use chunks to encode YC tag.
            let duplex_tag: String = columns
                .chunk_by(|column, next| column.is_concordant() && next.is_concordant())
                .map(|chunk| {
                    if chunk[0].is_concordant() {
                        chunk.len().to_string()
                    } else {
                        (chunk[0].letter() as char).to_string()
                    }
                })
                .collect();
            // Append the duplex segment to the YC tag.
            case.tag.push_str(&duplex_tag);
            // Append consensus bases and R1/R2 bases.
            case.seq
                .extend(columns.iter().map(|column| column.consensus_base));
            case.r1
                .extend(columns.iter().filter_map(|column| column.r1_base));
            case.r2
                .extend(columns.iter().filter_map(|column| column.r2_base));
            // Right overhang: append bases, counts, and delimiter.
            case.tag.push(right.delimiter());
            case.tag.push_str(&right.count());
            case.push_overhang(&right);
            case
        })
}

/// An overhang of a random read.
#[derive(Debug)]
struct RandomOverhang {
    bases: Vec<u8>,
    strand: Strand,
}

impl RandomOverhang {
    /// Returns the YC count of an overhang, which is empty for no bases.
    fn count(&self) -> String {
        if self.bases.is_empty() {
            String::new()
        } else {
            self.bases.len().to_string()
        }
    }

    /// Returns the YC delimiter for the strand of an overhang.
    fn delimiter(&self) -> char {
        match self.strand {
            R1 => '+',
            R2 => '-',
        }
    }
}

/// Strategy for a random left overhang. Proportions are selected based on
/// HG002.
fn left_overhang_strategy() -> impl Strategy<Value = RandomOverhang> {
    let bases_strategy = prop_oneof![
        10 => vec(base_strategy(), 0),
        2 => vec(base_strategy(), 1..50),
        5 => vec(base_strategy(), 50..200),
        3 => vec(base_strategy(), 200..400),
    ];
    let strand_strategy = prop_oneof![19 => Just(R1), 1 => Just(R2)];
    (bases_strategy, strand_strategy).prop_map(|(bases, strand)| RandomOverhang { bases, strand })
}

/// Strategy for a random right overhang. In HG002, no read has one, but we
/// still create them to build edge cases.
fn right_overhang_strategy() -> impl Strategy<Value = RandomOverhang> {
    prop_oneof![
        18 => (vec(base_strategy(), 0), Just(R1)),
        1 => (vec(base_strategy(), 1..20), Just(R1)),
        1 => (vec(base_strategy(), 0..20), Just(R2)),
    ]
    .prop_map(|(bases, strand)| RandomOverhang { bases, strand })
}

/// One duplex column of a random read, consensus base and R1/R2 bases.
#[derive(Debug, Clone, Copy)]
struct RandomColumn {
    consensus_base: u8,
    r1_base: Option<u8>,
    r2_base: Option<u8>,
}

impl RandomColumn {
    /// Returns `true` for a concordant column.
    fn is_concordant(&self) -> bool {
        self.r1_base.is_some() && self.r1_base == self.r2_base
    }

    /// Returns the YC letter for a discordant column, found by searching
    /// [`letter_base_type`], the table the parser decodes letters with.
    fn letter(&self) -> u8 {
        (b'A'..=b'Z')
            .find(|&letter| match letter_base_type(letter) {
                Some(BaseType::Mismatch { r1, r2 }) => {
                    self.r1_base == Some(r1) && self.r2_base == Some(r2)
                }
                Some(BaseType::Indel { base, strand: R1 }) => {
                    self.r1_base == Some(base) && self.r2_base.is_none()
                }
                Some(BaseType::Indel { base, strand: R2 }) => {
                    self.r2_base == Some(base) && self.r1_base.is_none()
                }
                _ => false,
            })
            .expect("every discordant column has a letter")
    }
}

/// Strategy for random duplex columns representing an intramolecular consensus
/// read's duplex segment:
/// 1. Starting block of discordant columns, because the central chunks
///    always start with concordant columns, then
/// 2. 1-5 runs of alternating concordant and discordant columns.
///
/// A few reads have no duplex columns.
fn duplex_strategy() -> impl Strategy<Value = Vec<RandomColumn>> {
    let first_block_strategy =
        prop_oneof![9 => vec(discordant_strategy(), 0), 1 => discordant_block_strategy()];
    // 1 to 5 segments, each a run of concordant bases and the discordant
    // block after it.
    let segments_strategy = vec(
        (concordant_run_strategy(), discordant_block_strategy()),
        1..6,
    );
    let columns_strategy =
        (first_block_strategy, segments_strategy).prop_map(|(first_block, segments)| {
            let mut columns = first_block;
            for (run, block) in segments {
                columns.extend(run);
                columns.extend(block);
            }
            columns
        });
    prop_oneof![1 => vec(concordant_strategy(), 0), 19 => columns_strategy]
}

/// Strategy for a run of concordant columns. In HG002, runs have a
/// median of 35 columns and reach a few hundred.
fn concordant_run_strategy() -> impl Strategy<Value = Vec<RandomColumn>> {
    prop_oneof![
        1 => vec(concordant_strategy(), 1..10),
        3 => vec(concordant_strategy(), 10..80),
        1 => vec(concordant_strategy(), 80..300),
    ]
}

/// Strategy for a block of discordant columns, which may be empty. In
/// HG002, 94% of blocks are one column, and a few are longer than 10.
fn discordant_block_strategy() -> impl Strategy<Value = Vec<RandomColumn>> {
    prop_oneof![
        30 => vec(discordant_strategy(), 0),
        60 => vec(discordant_strategy(), 1),
        8 => vec(discordant_strategy(), 2..6),
        2 => vec(discordant_strategy(), 6..20),
    ]
}

/// Strategy for a concordant column.
fn concordant_strategy() -> impl Strategy<Value = RandomColumn> {
    base_strategy().prop_map(|base| RandomColumn {
        consensus_base: base,
        r1_base: Some(base),
        r2_base: Some(base),
    })
}

/// Strategy for a discordant column. In HG002, about half are
/// mismatches and the rest are split between R1-only and R2-only
/// indels.
fn discordant_strategy() -> impl Strategy<Value = RandomColumn> {
    prop_oneof![
        // Mismatch.
        2 => (base_strategy(), base_strategy(), any::<bool>())
            .prop_filter("R1 and R2 bases differ", |(r1, r2, _)| r1 != r2)
            .prop_map(|(r1, r2, consensus_is_r2)| RandomColumn {
                consensus_base: if consensus_is_r2 { r2 } else { r1 },
                r1_base: Some(r1),
                r2_base: Some(r2),
            }),
        // Indel, base is on R1.
        1 => base_strategy().prop_map(|base| RandomColumn {
            consensus_base: base,
            r1_base: Some(base),
            r2_base: None,
        }),
        // Indel, base is on R2.
        1 => base_strategy().prop_map(|base| RandomColumn {
            consensus_base: base,
            r1_base: None,
            r2_base: Some(base),
        }),
    ]
}

/// Strategy for a random base.
fn base_strategy() -> impl Strategy<Value = u8> {
    prop::sample::select(b"ACGT".as_slice())
}
