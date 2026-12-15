//! Tests for the run summary in `src/summary.rs`.
//!
//! The tests follow the order of `src/summary.rs`: [`Summary::add`], then
//! [`Summary::write_to`]. The line [`Summary`] displays as is checked by
//! every successful run in `tests/cli.rs`.

use sbx_smearer::smear::{QualityScores, SmearError};
use sbx_smearer::summary::{RejectedByReason, Summary};
use sbx_smearer::yc::YcError;

// Summary::add

/// Checks the counts of a summary after adding each list of reads.
#[test]
fn added_reads_match_expected_counts() {
    let cases = added_read_cases();
    // Add each list of reads, as a length and the result of smearing, to a new
    // summary.
    let summaries: Vec<Summary> = cases
        .iter()
        .map(|case| {
            case.reads
                .iter()
                .fold(new_summary(), |summary, (bases, smeared)| {
                    summary.add(*bases, smeared)
                })
        })
        .collect();
    // Summaries should have the expected counts.
    let expected: Vec<Summary> = cases.iter().map(|case| case.summary.clone()).collect();
    assert_eq!(summaries, expected);
}

/// A list of reads with the summary adding them should give.
struct AddedReadsCase {
    /// Length of each read and the result of smearing it.
    reads: Vec<(usize, Result<usize, SmearError>)>,
    /// Expected summary.
    summary: Summary,
}

/// Returns lists of reads with the summary each list gives.
fn added_read_cases() -> Vec<AddedReadsCase> {
    vec![
        // Smeared reads, with and without ambiguous duplex bases.
        AddedReadsCase {
            reads: vec![(16, Ok(1)), (8, Ok(0)), (18, Ok(4))],
            summary: Summary {
                total_reads: 3,
                smeared_reads: 3,
                total_bases: 42,
                ambiguous_duplex_bases: 5,
                ..new_summary()
            },
        },
        // Smeared and rejected reads, with a different count for each reject
        // reason, so that a reason counted under another's key shows.
        AddedReadsCase {
            reads: [
                vec![(16, Ok(2)), (8, Ok(0))],
                vec![(3, Err(SmearError::YcMissing)); 6],
                vec![(3, Err(unparsable())); 1],
                vec![(3, Err(length_mismatch())); 2],
                vec![(3, Err(base_mismatch())); 3],
                vec![(3, Err(already_smeared())); 4],
                vec![(3, Err(quality_mismatch())); 5],
            ]
            .concat(),
            summary: Summary {
                total_reads: 23,
                smeared_reads: 2,
                rejected_reads: 21,
                rejected_by_reason: RejectedByReason {
                    yc_missing: 6,
                    yc_unparsable: 1,
                    yc_length_mismatch: 2,
                    yc_base_mismatch: 3,
                    already_smeared: 4,
                    quality_mismatch: 5,
                },
                total_bases: 87,
                ambiguous_duplex_bases: 2,
                ..new_summary()
            },
        },
    ]
}

/// Returns a summary of no reads, with the Demux quality scores.
fn new_summary() -> Summary {
    Summary::new("r.fastq", "-", false, QualityScores::DEMUX)
}

/// Returns the reject reason for a YC tag that doesn't parse.
fn unparsable() -> SmearError {
    SmearError::Yc(YcError::Unparsable("bad count".to_string()))
}

/// Returns the reject reason for a YC tag of the wrong length.
fn length_mismatch() -> SmearError {
    SmearError::Yc(YcError::LengthMismatch {
        expanded: 4,
        read: 3,
    })
}

/// Returns the reject reason for a base that its YC letter doesn't give.
fn base_mismatch() -> SmearError {
    SmearError::Yc(YcError::BaseMismatch {
        pos: 1,
        letter: b'R',
        base: b'C',
    })
}

/// Returns the reject reason for a read Demux 1.2 has already smeared.
fn already_smeared() -> SmearError {
    SmearError::AlreadySmeared { pos: 1 }
}

/// Returns the reject reason for a quality that isn't its base type's.
fn quality_mismatch() -> SmearError {
    SmearError::QualityMismatch {
        pos: 1,
        expected: b'H',
        quality: b'7',
    }
}

// Summary::write_to

/// Checks the JSON text of each summary, including its key order.
#[test]
fn json_matches_expected() {
    let cases = json_cases();
    // Write each summary as JSON.
    let written: Vec<String> = cases
        .iter()
        .map(|(summary, _)| {
            let mut json = Vec::new();
            summary.write_to(&mut json).unwrap();
            String::from_utf8(json).unwrap()
        })
        .collect();
    // JSON should match the expected text.
    let expected: Vec<String> = cases.iter().map(|(_, json)| json.to_string()).collect();
    assert_eq!(written, expected);
}

/// Returns summaries with the JSON text each is written as.
fn json_cases() -> Vec<(Summary, &'static str)> {
    vec![(
        Summary {
            total_reads: 10,
            smeared_reads: 7,
            rejected_reads: 3,
            rejected_by_reason: RejectedByReason {
                yc_unparsable: 1,
                already_smeared: 2,
                ..RejectedByReason::default()
            },
            total_bases: 1500,
            ambiguous_duplex_bases: 12,
            ..Summary::new("-", "out.fastq.gz", true, QualityScores::DEMUX)
        },
        concat!(
            r#"{
  "version": ""#,
            env!("CARGO_PKG_VERSION"),
            r#"",
  "input": "-",
  "output": "out.fastq.gz",
  "lenient": true,
  "output_quality_scores": "7H&9",
  "total_reads": 10,
  "smeared_reads": 7,
  "rejected_reads": 3,
  "rejected_by_reason": {
    "yc_missing": 0,
    "yc_unparsable": 1,
    "yc_length_mismatch": 0,
    "yc_base_mismatch": 0,
    "already_smeared": 2,
    "quality_mismatch": 0
  },
  "total_bases": 1500,
  "ambiguous_duplex_bases": 12
}
"#
        ),
    )]
}
