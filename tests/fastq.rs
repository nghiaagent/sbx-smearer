//! Tests for FASTQ reading and writing in `src/fastq.rs`.
//!
//! The tests follow the order of `src/fastq.rs`: [`Record::open`] on input it
//! rejects, [`Record::name`] and [`Record::yc`], then [`Record::write_to`].
//! Records are read with [`Record::open`], from one temporary file per case.

use std::sync::atomic::{AtomicUsize, Ordering};

use needletail::errors::{ParseError, ParseErrorKind};
use sbx_smearer::fastq::Record;

// Record::open

/// Checks that each bad input gives its expected [`ParseErrorKind`].
#[test]
fn rejects_bad_input() {
    let cases = bad_input_cases();
    // Read each bad input and keep the kind of its error.
    let kinds: Vec<ParseErrorKind> = cases
        .iter()
        .map(|&(text, _)| read_text(text).unwrap_err().kind)
        .collect();
    // Errors should be of the expected kinds.
    let expected: Vec<ParseErrorKind> = cases.into_iter().map(|(_, kind)| kind).collect();
    assert_eq!(kinds, expected);
}

/// Returns bad inputs with the kind of error each should give.
fn bad_input_cases() -> Vec<(&'static [u8], ParseErrorKind)> {
    vec![
        // FASTA, not FASTQ.
        (b">r\nACG\n", ParseErrorKind::InvalidStart),
        // No input.
        (b"", ParseErrorKind::EmptyFile),
        // Neither FASTQ nor FASTA.
        (b"r\nACG\n+\nHHH\n", ParseErrorKind::UnknownFormat),
        // Qualities shorter than the sequence.
        (b"@r\nACG\n+\nHH\n", ParseErrorKind::UnequalLengths),
        // No `+` separator line.
        (b"@r\nACG\nHHH\nHHH\n", ParseErrorKind::InvalidSeparator),
        // A second record that starts with something other than `@`.
        (
            b"@r\nACG\n+\nHHH\nr\nACG\n+\nHHH\n",
            ParseErrorKind::InvalidStart,
        ),
    ]
}

/// Reads every record of a FASTQ text through a temporary file.
fn read_text(text: &'static [u8]) -> Result<Vec<Record>, ParseError> {
    static FILES: AtomicUsize = AtomicUsize::new(0);
    let number = FILES.fetch_add(1, Ordering::Relaxed);
    let name = format!("sbx-smearer-{}-{number}.fastq", std::process::id());
    let path = std::env::temp_dir().join(name);
    std::fs::write(&path, text).unwrap();
    let records = Record::open(&path).and_then(|records| records.collect());
    std::fs::remove_file(&path).unwrap();
    records
}

// Record::name and Record::yc

/// Checks the read name and YC value found in each header.
#[test]
fn header_fields_match_expected() {
    let cases = header_cases();
    // Find the name and YC value of each header.
    let fields: Vec<(String, Option<String>)> = cases
        .iter()
        .map(|case| {
            let record = record(case.header, "A", "H");
            (record.name().to_string(), record.yc().map(str::to_string))
        })
        .collect();
    // Found fields should match the expected ones.
    let expected: Vec<(String, Option<String>)> = cases
        .iter()
        .map(|case| (case.name.to_string(), case.yc.map(str::to_string)))
        .collect();
    assert_eq!(fields, expected);
}

/// A test FASTQ header with read name and YC value.
struct HeaderCase {
    /// Header line without the leading `@`.
    header: &'static [u8],
    /// Expected [`Record::name`].
    name: &'static str,
    /// Expected [`Record::yc`].
    yc: Option<&'static str>,
}

/// Returns headers with the read name and YC value of each.
fn header_cases() -> Vec<HeaderCase> {
    vec![
        HeaderCase {
            header: b"r1:15|5\tYC:Z:+3+",
            name: "r1:15|5",
            yc: Some("+3+"),
        },
        HeaderCase {
            header: b"r2 YC:Z:1+2+ XX:i:1",
            name: "r2",
            yc: Some("1+2+"),
        },
        HeaderCase {
            header: b"r3\tXX:i:1\tYC:Z:+1+",
            name: "r3",
            yc: Some("+1+"),
        },
        HeaderCase {
            header: b"r4 XX:i:1",
            name: "r4",
            yc: None,
        },
        HeaderCase {
            header: b"r5",
            name: "r5",
            yc: None,
        },
        HeaderCase {
            header: b"r6\xff YC:Z:+1+",
            name: "r6\u{FFFD}",
            yc: Some("+1+"),
        },
        HeaderCase {
            header: b"r7 YC:Z:+1\xff+",
            name: "r7",
            yc: None,
        },
    ]
}

/// Returns a [`Record`] from its header, sequence and qualities.
fn record(header: &[u8], seq: &str, qual: &str) -> Record {
    Record {
        header: header.to_vec(),
        seq: seq.as_bytes().to_vec(),
        qual: qual.as_bytes().to_vec(),
    }
}

// Record::write_to

/// Checks that each FASTQ text is read and written out as expected.
#[test]
fn written_records_match_expected() {
    let cases = written_cases();
    // Read each FASTQ text and write its records back out.
    let written: Vec<Vec<u8>> = cases
        .iter()
        .map(|&(text, _)| {
            let mut out = Vec::new();
            for record in read_text(text).unwrap() {
                record.write_to(&mut out).unwrap();
            }
            out
        })
        .collect();
    // Written FASTQ should match the expected text.
    let expected: Vec<Vec<u8>> = cases.iter().map(|&(_, text)| text.to_vec()).collect();
    assert_eq!(written, expected);
}

/// Returns FASTQ texts with the text each should be written out as.
fn written_cases() -> Vec<(&'static [u8], &'static [u8])> {
    vec![
        // Two records, YC after a TAB and after a space with another field
        // after it, are written back unchanged.
        (
            b"@r1:15|5\tYC:Z:+3+\nACG\n+\nHHH\n@r2 YC:Z:1+2+ XX:i:1\nTAC\n+\n7H&\n",
            b"@r1:15|5\tYC:Z:+3+\nACG\n+\nHHH\n@r2 YC:Z:1+2+ XX:i:1\nTAC\n+\n7H&\n",
        ),
        // A header that is not UTF-8 is written back unchanged.
        (
            b"@r3\xff YC:Z:+3+\nACG\n+\nHHH\n",
            b"@r3\xff YC:Z:+3+\nACG\n+\nHHH\n",
        ),
        // CRLF line endings are written as LF.
        (
            b"@r4 YC:Z:+3+\r\nACG\r\n+\r\nHHH\r\n",
            b"@r4 YC:Z:+3+\nACG\n+\nHHH\n",
        ),
        // A name on the separator line is dropped.
        (b"@r5\nACG\n+r5\nHHH\n", b"@r5\nACG\n+\nHHH\n"),
    ]
}
