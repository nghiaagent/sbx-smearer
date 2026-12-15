//! Tests for indel smearing in `src/smear.rs`.
//!
//! The tests follow the order of `src/smear.rs`: [`Record::smear`],
//! [`Alignment::smear`] on random alignments, [`Alignment::ambiguity_mask`] on
//! the Demux appendix examples, then [`QualityScores`].

use std::iter::repeat_n;

use proptest::collection::vec;
use proptest::prelude::*;
use sbx_smearer::alignment::{Alignment, Op};
use sbx_smearer::fastq::Record;
use sbx_smearer::smear::QualityScores;
use sbx_smearer::yc::{Overhang, Strand};

// Record::smear

/// Checks the qualities and ambiguous duplex count of each smeared record.
#[test]
fn smeared_records_match_expected() {
    let cases = smeared_cases();
    // Smear each record.
    let smeared: Vec<(String, usize)> = cases
        .iter()
        .map(|case| {
            let mut record = record(case.header, case.seq, case.qual);
            let ambiguous_bases = record.smear(QualityScores::DEMUX).unwrap();
            (String::from_utf8(record.qual).unwrap(), ambiguous_bases)
        })
        .collect();
    // Smeared qualities and counts should match the expected ones.
    let expected: Vec<(String, usize)> = cases
        .iter()
        .map(|case| (case.smeared.to_string(), case.ambiguous_bases))
        .collect();
    assert_eq!(smeared, expected);
}

/// A test case with the qualities and ambiguous duplex count the smear should
/// give.
struct SmearedCase {
    header: &'static str,
    seq: &'static str,
    qual: &'static str,
    /// Expected qualities after the smear.
    smeared: &'static str,
    /// Expected number of ambiguous duplex bases.
    ambiguous_bases: usize,
}

/// Returns records with their smeared qualities and ambiguous duplex counts.
fn smeared_cases() -> Vec<SmearedCase> {
    vec![
        SmearedCase {
            header: "r1 YC:Z:+5LLQZ7+",
            seq: "TGCACAACTACCCGTG",
            qual: "HHHHH&&&&HHHHHHH",
            smeared: "HHHHH&&&&9HHHHHH",
            ambiguous_bases: 1,
        },
        SmearedCase {
            header: "r2\tYC:Z:2+4-2",
            seq: "ACGTTGCA",
            qual: "77HHHH77",
            smeared: "77HHHH77",
            ambiguous_bases: 0,
        },
        SmearedCase {
            header: "r3 YC:Z:+6RXI3Z5+",
            seq: "TGCAATATACTTTGCGTG",
            qual: "HHHHHH&&&HHH&HHHHH",
            smeared: "HHHH99&&&H99&HHHHH",
            ambiguous_bases: 4,
        },
        SmearedCase {
            header: "r4 YC:Z:+6L1ZLQ5+",
            seq: "TGCACAACTACCCGTG",
            qual: "HHHHHH&H&&&HHHHH",
            smeared: "HHHHH9&H&&&HHHHH",
            ambiguous_bases: 1,
        },
    ]
}

/// Returns a [`Record`] from its header, sequence and qualities.
fn record(header: &str, seq: &str, qual: &str) -> Record {
    Record {
        header: header.as_bytes().to_vec(),
        seq: seq.as_bytes().to_vec(),
        qual: qual.as_bytes().to_vec(),
    }
}

/// Checks the reason each bad record is rejected, and that a rejected record
/// is left unchanged.
#[test]
fn rejects_bad_records() {
    let cases = bad_record_cases();
    // Smear each record and keep the reason it failed.
    let reasons: Vec<(&str, bool)> = cases
        .iter()
        .map(|case| {
            let original = record(case.header, case.seq, case.qual);
            let mut smeared = original.clone();
            let reason = smeared.smear(QualityScores::DEMUX).unwrap_err().key();
            (reason, smeared == original)
        })
        .collect();
    // Reasons should match the expected ones; no record should change.
    let expected: Vec<(&str, bool)> = cases.iter().map(|case| (case.reason, true)).collect();
    assert_eq!(reasons, expected);
}

/// A test record with the reason the smear should reject it.
struct BadRecordCase {
    header: &'static str,
    seq: &'static str,
    qual: &'static str,
    /// Expected [`SmearError::key`].
    reason: &'static str,
}

/// Returns bad records with the reason each should be rejected.
fn bad_record_cases() -> Vec<BadRecordCase> {
    vec![
        // No YC tag.
        BadRecordCase {
            header: "r1",
            seq: "ACG",
            qual: "HHH",
            reason: "yc_missing",
        },
        // A YC tag that doesn't parse.
        BadRecordCase {
            header: "r2 YC:Z:+3",
            seq: "ACG",
            qual: "HHH",
            reason: "yc_unparsable",
        },
        // A YC tag for a different read length.
        BadRecordCase {
            header: "r3 YC:Z:+4+",
            seq: "ACG",
            qual: "HHH",
            reason: "yc_length_mismatch",
        },
        // A consensus base that is neither base of its YC letter (R is A/G).
        BadRecordCase {
            header: "r4 YC:Z:+1R1+",
            seq: "ACA",
            qual: "H&H",
            reason: "yc_base_mismatch",
        },
        // Qualities Demux 1.2 has already smeared.
        BadRecordCase {
            header: "r5 YC:Z:+3+",
            seq: "ACG",
            qual: "H9H",
            reason: "already_smeared",
        },
        // A simplex tail quality on a concordant base.
        BadRecordCase {
            header: "r6 YC:Z:+3+",
            seq: "ACG",
            qual: "H7H",
            reason: "quality_mismatch",
        },
        // A quality outside the three scores.
        BadRecordCase {
            header: "r7 YC:Z:+3+",
            seq: "ACG",
            qual: "HIH",
            reason: "quality_mismatch",
        },
    ]
}

// Alignment::smear on random alignments

proptest! {
    /// Checks that only concordant bases change, and only to the ambiguous
    /// duplex quality score.
    #[test]
    fn only_concordant_bases_become_ambiguous((seq, alignment) in read_strategy()) {
        let scores = QualityScores::DEMUX;
        let smeared = alignment.smear(&seq, scores);
        let before = base_type_qualities(&alignment, scores);
        prop_assert_eq!(smeared.qual.len(), seq.len());
        for (pos, (&after, &before)) in smeared.qual.iter().zip(&before).enumerate() {
            let made_ambiguous = before == scores.concordant && after == scores.ambiguous;
            prop_assert!(after == before || made_ambiguous, "base {}", pos);
        }
        let ambiguous_bases = smeared.qual.iter().filter(|&&quality| quality == scores.ambiguous).count();
        prop_assert_eq!(smeared.ambiguous_bases, ambiguous_bases);
    }

    /// Checks that the ambiguous duplex count doesn't depend on the quality
    /// characters, even when the ambiguous duplex character is also the
    /// concordant one.
    #[test]
    fn ambiguous_count_does_not_depend_on_quality_scores((seq, alignment) in read_strategy()) {
        let same_character: QualityScores = "7H&H".parse().unwrap();
        prop_assert_eq!(
            alignment.smear(&seq, same_character).ambiguous_bases,
            alignment.smear(&seq, QualityScores::DEMUX).ambiguous_bases
        );
    }

    /// Checks that simplex tail bases keep the simplex tail quality score.
    #[test]
    fn overhangs_are_never_smeared((seq, alignment) in read_strategy()) {
        let scores = QualityScores::DEMUX;
        let smeared = alignment.smear(&seq, scores);
        let duplex = alignment.duplex_range();
        prop_assert!(smeared.qual[..duplex.start].iter().all(|&quality| quality == scores.simplex));
        prop_assert!(smeared.qual[duplex.end..].iter().all(|&quality| quality == scores.simplex));
    }

    /// Checks that with no indel to move, no base becomes an ambiguous duplex
    /// base.
    #[test]
    fn reads_without_indels_are_unchanged((seq, mut alignment) in read_strategy()) {
        let scores = QualityScores::DEMUX;
        for op in alignment.duplex.iter_mut().filter(|op| op.is_indel()) {
            *op = Op::Match;
        }
        prop_assert_eq!(alignment.smear(&seq, scores).qual, base_type_qualities(&alignment, scores));
    }
}

/// Returns the qualities a read has before the smear: the quality score of each
/// base type.
fn base_type_qualities(alignment: &Alignment, scores: QualityScores) -> Vec<u8> {
    let left = repeat_n(scores.simplex, alignment.left.len);
    let duplex = alignment.duplex.iter().map(|op| match op {
        Op::Match => scores.concordant,
        _ => scores.discordant,
    });
    let right = repeat_n(scores.simplex, alignment.right.len);
    left.chain(duplex).chain(right).collect()
}

const BASES: &[u8] = b"ACGT";

/// Returns random reads and alignments from a low-entropy alphabet, so runs
/// and repeats are common, with indels and mismatches, plus
/// overhangs.
fn read_strategy() -> impl Strategy<Value = (Vec<u8>, Alignment)> {
    // One duplex base: A or C, with an op that is an indel, a
    // mismatch against G or T, or (most often) concordant.
    let column_strategy = (0..2usize, 0..6u8, 0..2usize).prop_map(|(base, kind, other)| {
        let base = BASES[base];
        let other = BASES[2 + other];
        let op = match kind {
            0 => Op::R1Only(base),
            1 => Op::R2Only(base),
            2 => Op::Mismatch {
                r1: base,
                r2: other,
            },
            _ => Op::Match,
        };
        (base, op)
    });
    (
        vec(column_strategy, 0..60),
        0..5usize,
        0..5usize,
        any::<bool>(),
    )
        .prop_map(|(columns, left_len, right_len, left_from_r1)| {
            let left_bases = (0..left_len).map(|index| BASES[index % 4]);
            let duplex_bases = columns.iter().map(|&(base, _)| base);
            let right_bases = (0..right_len).map(|index| BASES[(index + 1) % 4]);
            let seq = left_bases.chain(duplex_bases).chain(right_bases).collect();
            let (left_strand, right_strand) = if left_from_r1 {
                (Strand::R1, Strand::R2)
            } else {
                (Strand::R2, Strand::R1)
            };
            let alignment = Alignment {
                left: Overhang {
                    len: left_len,
                    strand: left_strand,
                },
                duplex: columns.into_iter().map(|(_, op)| op).collect(),
                right: Overhang {
                    len: right_len,
                    strand: right_strand,
                },
            };
            (seq, alignment)
        })
}

// Alignment::ambiguity_mask

/// Checks the masks of the Demux appendix examples. The appendix runs its
/// examples in the order used here: group left, then mark sweeping right.
#[test]
fn appendix_masks_match_expected() {
    let cases = appendix_cases();
    // Find the positions each example marks.
    let masks: Vec<String> = cases
        .iter()
        .map(|&(consensus, notation, _)| {
            bits(&appendix_alignment(notation, consensus).ambiguity_mask(consensus.as_bytes()))
        })
        .collect();
    // Masks should match the appendix tables.
    let expected: Vec<String> = cases.iter().map(|&(_, _, mask)| mask.to_string()).collect();
    assert_eq!(masks, expected);
}

/// Returns the Demux appendix examples (consensus, ops in the appendix
/// notation) with the mask each gives.
fn appendix_cases() -> Vec<(&'static str, &'static str, &'static str)> {
    vec![
        // Example 1.
        ("CAACTACC", "==I=III=", "01000100"),
        // Example 2.
        ("ATATACTTTG", "==XDD===I=", "1111101110"),
    ]
}

/// Returns an alignment with no overhangs from the appendix notation: `=`
/// match, `X` mismatch, `I` and `D` indels (R2-only and R1-only here;
/// which strand has the base does not matter to the passes).
fn appendix_alignment(notation: &str, consensus: &str) -> Alignment {
    let duplex = notation
        .bytes()
        .zip(consensus.bytes())
        .map(|(symbol, base)| match symbol {
            b'=' => Op::Match,
            b'X' => Op::Mismatch { r1: base, r2: b'N' },
            b'I' => Op::R2Only(base),
            b'D' => Op::R1Only(base),
            _ => panic!("unknown symbol {}", symbol as char),
        })
        .collect();
    let empty = Overhang {
        len: 0,
        strand: Strand::R1,
    };
    Alignment {
        left: empty,
        duplex,
        right: empty,
    }
}

/// Writes a mask as `0` and `1`.
fn bits(mask: &[bool]) -> String {
    mask.iter()
        .map(|&marked| if marked { '1' } else { '0' })
        .collect()
}

// QualityScores

/// Checks the quality scores parsed from each `--output-quality-scores`
/// value.
#[test]
fn quality_scores_match_expected() {
    let cases = quality_score_cases();
    // Parse each value, keeping only whether it parsed and to what.
    let parsed: Vec<Option<QualityScores>> =
        cases.iter().map(|&(text, _)| text.parse().ok()).collect();
    // Parsed quality scores should match the expected ones.
    let expected: Vec<Option<QualityScores>> = cases.iter().map(|&(_, scores)| scores).collect();
    assert_eq!(parsed, expected);
}

/// Returns `--output-quality-scores` values with the quality scores each
/// gives, or `None` if it is rejected.
fn quality_score_cases() -> Vec<(&'static str, Option<QualityScores>)> {
    vec![
        // The Demux default.
        ("7H&9", Some(QualityScores::DEMUX)),
        // Other characters.
        (
            "5I&:",
            Some(QualityScores {
                simplex: b'5',
                concordant: b'I',
                discordant: b'&',
                ambiguous: b':',
            }),
        ),
        // Too few characters.
        ("7H&", None),
        // A space, which is not a quality character.
        ("7H& ", None),
    ]
}

/// Checks that each `--output-quality-scores` value that parses is written
/// back as the same text.
#[test]
fn quality_scores_write_back_as_parsed() {
    let cases = quality_score_cases();
    // Parse each value and write back the ones that parse.
    let written: Vec<String> = cases
        .iter()
        .filter_map(|&(text, _)| text.parse::<QualityScores>().ok())
        .map(|scores| scores.to_string())
        .collect();
    // Written text should match the values that parse.
    let expected: Vec<String> = cases
        .iter()
        .filter(|(_, scores)| scores.is_some())
        .map(|&(text, _)| text.to_string())
        .collect();
    assert_eq!(written, expected);
}
