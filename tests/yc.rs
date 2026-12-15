//! Tests for the `YC` tag parser in `src/yc.rs`.
//!
//! The tests follow the order of `src/yc.rs`: [`Yc::parse`], [`Yc::len`],
//! [`Yc::to_base_types`], [`YcError`], then [`letter_base_type`].

use sbx_smearer::yc::BaseType::*;
use sbx_smearer::yc::Strand::{R1, R2};
use sbx_smearer::yc::*;

// Yc::parse

/// Checks that each known tag parses to its expected [`Yc`].
#[test]
fn parsed_tags_match_expected() {
    let cases = tag_cases();
    // Parse each tag.
    let parsed: Vec<Yc> = cases
        .iter()
        .map(|(tag, _)| Yc::parse(tag).unwrap())
        .collect();
    // Parsed tags should match the expected ones.
    let expected: Vec<Yc> = cases.into_iter().map(|(_, yc)| yc).collect();
    assert_eq!(parsed, expected);
}

/// Returns known tags with the [`Yc`] each should parse to.
fn tag_cases() -> Vec<(&'static str, Yc)> {
    vec![
        // Worked examples from Roche's "Interpreting SBX-D reads" page.
        (
            "+8+",
            Yc {
                left: overhang(0, R1),
                duplex: vec![run(8)],
                right: overhang(0, R1),
            },
        ),
        (
            "3+6+",
            Yc {
                left: overhang(3, R1),
                duplex: vec![run(6)],
                right: overhang(0, R1),
            },
        ),
        (
            "+1WK1I1L+",
            Yc {
                left: overhang(0, R1),
                duplex: vec![
                    run(1),
                    letter(b'W'),
                    letter(b'K'),
                    run(1),
                    letter(b'I'),
                    run(1),
                    letter(b'L'),
                ],
                right: overhang(0, R1),
            },
        ),
        (
            "+QO8II+",
            Yc {
                left: overhang(0, R1),
                duplex: vec![
                    letter(b'Q'),
                    letter(b'O'),
                    run(8),
                    letter(b'I'),
                    letter(b'I'),
                ],
                right: overhang(0, R1),
            },
        ),
        // Example tags from public HG002 data.
        (
            "+37Z58Z61Z79Z48+",
            Yc {
                left: overhang(0, R1),
                duplex: vec![
                    run(37),
                    letter(b'Z'),
                    run(58),
                    letter(b'Z'),
                    run(61),
                    letter(b'Z'),
                    run(79),
                    letter(b'Z'),
                    run(48),
                ],
                right: overhang(0, R1),
            },
        ),
        (
            "+66K34I4DLLLLLLL67II25E+",
            Yc {
                left: overhang(0, R1),
                duplex: vec![
                    run(66),
                    letter(b'K'),
                    run(34),
                    letter(b'I'),
                    run(4),
                    letter(b'D'),
                    letter(b'L'),
                    letter(b'L'),
                    letter(b'L'),
                    letter(b'L'),
                    letter(b'L'),
                    letter(b'L'),
                    letter(b'L'),
                    run(67),
                    letter(b'I'),
                    letter(b'I'),
                    run(25),
                    letter(b'E'),
                ],
                right: overhang(0, R1),
            },
        ),
        // Synthetic tags for additional cases.
        (
            "12-200+",
            Yc {
                left: overhang(12, R2),
                duplex: vec![run(200)],
                right: overhang(0, R1),
            },
        ),
        (
            "5++",
            Yc {
                left: overhang(5, R1),
                duplex: vec![],
                right: overhang(0, R1),
            },
        ),
        (
            "6+2D3I1X4J2S1P5+",
            Yc {
                left: overhang(6, R1),
                duplex: vec![
                    run(2),
                    letter(b'D'),
                    run(3),
                    letter(b'I'),
                    run(1),
                    letter(b'X'),
                    run(4),
                    letter(b'J'),
                    run(2),
                    letter(b'S'),
                    run(1),
                    letter(b'P'),
                    run(5),
                ],
                right: overhang(0, R1),
            },
        ),
        (
            "+8-4",
            Yc {
                left: overhang(0, R1),
                duplex: vec![run(8)],
                right: overhang(4, R2),
            },
        ),
        (
            "+IPJXLQOZMRWBSYDVKHEF+",
            Yc {
                left: overhang(0, R1),
                duplex: b"IPJXLQOZMRWBSYDVKHEF"
                    .iter()
                    .map(|&byte| letter(byte))
                    .collect(),
                right: overhang(0, R1),
            },
        ),
    ]
}

/// Returns an [`Overhang`] of `len` bases from `strand`.
fn overhang(len: usize, strand: Strand) -> Overhang {
    Overhang { len, strand }
}

/// Returns a run of `len` concordant bases.
fn run(len: usize) -> Token {
    Token::Concordant(len)
}

/// Returns the token for a YC letter, with its base type from
/// [`letter_base_type`].
fn letter(letter: u8) -> Token {
    Token::Discordant {
        letter,
        base_type: letter_base_type(letter).expect("a YC letter"),
    }
}

// Yc::len

/// Checks that each tag describes its expected read length.
#[test]
fn lens_match_expected() {
    let cases = len_cases();
    // Find the read length each tag describes.
    let lens: Vec<usize> = cases
        .iter()
        .map(|&(tag, _)| Yc::parse(tag).unwrap().len())
        .collect();
    // Lengths should match the expected ones.
    let expected: Vec<usize> = cases.into_iter().map(|(_, len)| len).collect();
    assert_eq!(lens, expected);
}

/// Returns tags with the read length each describes.
fn len_cases() -> Vec<(&'static str, usize)> {
    vec![
        // Overhang bases count towards the length.
        ("12-200+", 212),
        ("5++", 5),
        // Example tags from public HG002 data: each letter is one base.
        ("+37Z58Z61Z79Z48+", 37 + 58 + 61 + 79 + 48 + 4),
        (
            "+66K34I4DLLLLLLL67II25E+",
            66 + 1 + 34 + 1 + 4 + 1 + 7 + 67 + 2 + 25 + 1,
        ),
    ]
}

// Yc::to_base_types

/// Checks the base type of every base each tag describes.
#[test]
fn base_types_match_expected() {
    let cases = base_type_cases();
    // Expand each tag into the labels of its base types.
    let expanded: Vec<String> = cases
        .iter()
        .map(|(tag, _)| labels(&Yc::parse(tag).unwrap().to_base_types()))
        .collect();
    // Labels should match the expected ones.
    let expected: Vec<String> = cases.into_iter().map(|(_, labels)| labels).collect();
    assert_eq!(expanded, expected);
}

/// Returns tags with the base type [`labels`] each should expand to.
fn base_type_cases() -> Vec<(&'static str, String)> {
    vec![
        // Worked examples from Roche's "Interpreting SBX-D reads" page.
        ("3+6+", "sss======".to_string()),
        ("+8+", "========".to_string()),
        ("+1WK1I1L+", "=xx=i=i".to_string()),
        ("+QO8II+", "ii========ii".to_string()),
        // Example tags from public HG002 data.
        (
            "+37Z58Z61Z79Z48+",
            format!(
                "{}i{}i{}i{}i{}",
                "=".repeat(37),
                "=".repeat(58),
                "=".repeat(61),
                "=".repeat(79),
                "=".repeat(48)
            ),
        ),
        (
            "+66K34I4DLLLLLLL67II25E+",
            format!(
                "{}x{}i{}x{}{}ii{}x",
                "=".repeat(66),
                "=".repeat(34),
                "=".repeat(4),
                "i".repeat(7),
                "=".repeat(67),
                "=".repeat(25)
            ),
        ),
    ]
}

/// Returns one character per base type:
/// `=` concordant, `s` simplex tail, `x` mismatch, `i` indel.
fn labels(base_types: &[BaseType]) -> String {
    base_types
        .iter()
        .map(|base_type| match base_type {
            Concordant => '=',
            Simplex => 's',
            Mismatch { .. } => 'x',
            Indel { .. } => 'i',
        })
        .collect()
}

/// Checks that discordant base types match the R1 and R2 bases and the strand
/// of their letter.
#[test]
fn discordant_base_types_match_expected() {
    let cases = discordant_cases();
    // Expand each tag into its base types.
    let expanded: Vec<Vec<BaseType>> = cases
        .iter()
        .map(|(tag, _)| Yc::parse(tag).unwrap().to_base_types())
        .collect();
    // Base types should match the expected ones.
    let expected: Vec<Vec<BaseType>> = cases
        .into_iter()
        .map(|(_, base_types)| base_types)
        .collect();
    assert_eq!(expanded, expected);
}

/// Returns tags with discordant bases and the base types each should expand
/// to.
fn discordant_cases() -> Vec<(&'static str, Vec<BaseType>)> {
    vec![
        // Z, as in the HG002 tag above: an indel with T on R2.
        (
            "+2Z1+",
            vec![
                Concordant,
                Concordant,
                Indel {
                    base: b'T',
                    strand: R2,
                },
                Concordant,
            ],
        ),
        // I: an indel with A on R1.
        (
            "1+I+",
            vec![
                Simplex,
                Indel {
                    base: b'A',
                    strand: R1,
                },
            ],
        ),
        // W: a mismatch, A on R1 and T on R2.
        (
            "+W1-1",
            vec![Mismatch { r1: b'A', r2: b'T' }, Concordant, Simplex],
        ),
    ]
}

// YcError

/// Checks that each malformed tag gives [`YcError::Unparsable`].
#[test]
fn rejects_bad_tags() {
    let cases = bad_tag_cases();
    // Parse each tag and keep the kind of its error.
    let reasons: Vec<&str> = cases
        .iter()
        .map(|tag| Yc::parse(tag).unwrap_err().key())
        .collect();
    // Every tag should fail to parse.
    let expected = vec!["yc_unparsable"; cases.len()];
    assert_eq!(reasons, expected);
}

/// Returns malformed tags. Only the kind of error is checked, not its
/// message.
fn bad_tag_cases() -> Vec<&'static str> {
    vec![
        // One delimiter.
        "+8",    // Three delimiters.
        "+8+1+", // A count with a leading zero.
        "+08+",  // A count of zero.
        "+0+",   // N is not a YC letter.
        "+8N+",  // YC letters are uppercase.
        "+8a+",  // A left overhang that is not a count.
        "x+8+",  // No tag.
        "",
    ]
}

// letter_base_type

/// Checks every YC letter against Roche's [discordant base lookup
/// table](https://roche-axelios.gitbook.io/xoos/tutorials/interpreting-sbx-reads/interpreting-sbx-d-reads#discordant-base-lookup-table),
/// and that every other uppercase letter is not a YC letter.
#[test]
fn letter_base_types_match_table() {
    // (letter, R1 base, R2 base)
    let table = vec![
        // R1 A
        (b'M', b'A', b'C'),
        (b'R', b'A', b'G'),
        (b'W', b'A', b'T'),
        (b'I', b'A', b'-'),
        // R1 C
        (b'B', b'C', b'A'),
        (b'S', b'C', b'G'),
        (b'Y', b'C', b'T'),
        (b'P', b'C', b'-'),
        // R1 G
        (b'D', b'G', b'A'),
        (b'V', b'G', b'C'),
        (b'K', b'G', b'T'),
        (b'J', b'G', b'-'),
        // R1 T
        (b'H', b'T', b'A'),
        (b'E', b'T', b'C'),
        (b'F', b'T', b'G'),
        (b'X', b'T', b'-'),
        // R1 -
        (b'L', b'-', b'A'),
        (b'Q', b'-', b'C'),
        (b'O', b'-', b'G'),
        (b'Z', b'-', b'T'),
    ];
    // Compare results from the tested function and this table.
    let decoded: Vec<Option<BaseType>> = table
        .iter()
        .map(|&(letter, _, _)| letter_base_type(letter))
        .collect();
    let expected: Vec<Option<BaseType>> = table
        .iter()
        .map(|&(_, r1, r2)| Some(base_type_from_bases(r1, r2)))
        .collect();
    assert_eq!(decoded, expected);

    // The remaining six uppercase letters are not YC letters
    // and should not be recognized.
    let others: Vec<u8> = (b'A'..=b'Z')
        .filter(|letter| {
            table
                .iter()
                .all(|&(table_letter, _, _)| table_letter != *letter)
        })
        .collect();
    assert_eq!(others, b"ACGNTU");
    assert!(
        others
            .iter()
            .all(|&letter| letter_base_type(letter).is_none())
    );
}

/// Returns the base type for one cell of Roche's table.
fn base_type_from_bases(r1: u8, r2: u8) -> BaseType {
    match (r1, r2) {
        (b'-', base) => Indel { base, strand: R2 },
        (base, b'-') => Indel { base, strand: R1 },
        (r1, r2) => Mismatch { r1, r2 },
    }
}
