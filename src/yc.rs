//! Parser for `YC` tags in SBX-D reads.
//!
//! A YC tag describes every base of the consensus read, from the start of R1
//! (sequencing orientation). Two delimiters split it into three segments:
//! `{left_overhang}{+|-}{duplex}{+|-}{right_overhang}`.
//!
//! - An overhang is a count of simplex tail bases, or empty for none. The
//!   delimiter next to it gives the strand they come from: `+` for R1, `-` for
//!   R2.
//! - In the duplex segment, a number is a run of concordant bases, and a letter
//!   is one discordant base. The letter encodes the R1 and R2 bases.
//!
//! For example, `34+56E55P32+` is 34 simplex tail bases from R1, 56
//! concordant bases, a mismatch (`E`: R1 `T`, R2 `C`), 55 concordant bases, an
//! indel (`P`: a `C` in R1 only), 32 concordant bases, and no right overhang.
//!
//! [`Yc::parse`] parses a tag into a [`Yc`], or a [`YcError`] if malformed.
//! [`Yc::to_base_types`] returns the base type of each base in a read.

use std::iter::repeat_n;

use thiserror::Error;

/// Parsed YC tag.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Yc {
    /// Simplex tail bases before the duplex segment.
    pub left: Overhang,
    /// Bases of the duplex segment.
    pub duplex: Vec<Token>,
    /// Simplex tail bases after the duplex segment.
    pub right: Overhang,
}

impl Yc {
    /// Parses the text of a YC tag.
    ///
    /// # Errors
    ///
    /// Returns [`YcError::Unparsable`] if the tag doesn't have exactly two
    /// delimiters, a count is malformed, or the duplex segment holds a
    /// character that is neither a digit nor a YC letter.
    pub fn parse(tag: &str) -> Result<Yc, YcError> {
        let bytes = tag.as_bytes();
        // Find the delimiters, which split the tag into its three segments.
        let delims: Vec<usize> = bytes
            .iter()
            .enumerate()
            .filter(|(_, byte)| **byte == b'+' || **byte == b'-')
            .map(|(index, _)| index)
            .collect();
        if delims.len() != 2 {
            return Err(YcError::Unparsable(format!(
                "expected exactly two delimiters, found {} in {tag:?}",
                delims.len()
            )));
        }
        // The text before, between and after the delimiters is the left
        // overhang, the duplex segment and the right overhang.
        let (left_delim, right_delim) = (delims[0], delims[1]);
        Ok(Yc {
            left: Overhang {
                len: parse_overhang(&tag[..left_delim], tag)?,
                strand: delimiter_strand(bytes[left_delim]),
            },
            duplex: parse_duplex(&tag[left_delim + 1..right_delim], tag)?,
            right: Overhang {
                len: parse_overhang(&tag[right_delim + 1..], tag)?,
                strand: delimiter_strand(bytes[right_delim]),
            },
        })
    }

    /// Returns the number of bases described by the tag, which should be the
    /// read length.
    pub fn len(&self) -> usize {
        // Saturate read length: counts that sum past `usize::MAX` must not wrap
        // round to a length that could match a read.
        self.duplex
            .iter()
            .map(|token| match token {
                Token::Concordant(len) => *len,
                Token::Discordant { .. } => 1,
            })
            .fold(self.left.len, usize::saturating_add)
            .saturating_add(self.right.len)
    }

    /// Returns `true` if the tag describes no bases.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns the base type of each base described by the tag.
    ///
    /// The result has [`Yc::len`] entries, however large the counts in the
    /// tag: `99999999999++` asks for 100 billion. Check the length against
    /// the read first, as [`Alignment::from_read`](crate::alignment::Alignment::from_read)
    /// does.
    pub fn to_base_types(&self) -> Vec<BaseType> {
        // Left overhang: all bases are simplex tail bases.
        let left = repeat_n(BaseType::Simplex, self.left.len);
        // Duplex: expand each token into its base types.
        let duplex = self.duplex.iter().flat_map(|token| match *token {
            Token::Concordant(len) => repeat_n(BaseType::Concordant, len),
            Token::Discordant { base_type, .. } => repeat_n(base_type, 1),
        });
        // Right overhang: all bases are simplex tail bases.
        let right = repeat_n(BaseType::Simplex, self.right.len);
        left.chain(duplex).chain(right).collect()
    }
}

/// An overhang: the simplex tail bases on one side of the duplex segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Overhang {
    /// Number of bases in the overhang.
    pub len: usize,
    /// Strand the bases come from, given by the YC delimiter on this side: `+`
    /// for R1, `-` for R2.
    pub strand: Strand,
}

/// Strand a base comes from. Gives the strand of an overhang's bases, and the
/// one strand that has an indel's base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    R1,
    R2,
}

/// One token of the duplex segment: a run of concordant bases, or one
/// discordant base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Token {
    /// A run of concordant bases.
    Concordant(usize),
    /// One discordant base.
    Discordant {
        /// The YC letter, as written in the tag.
        letter: u8,
        /// The base type encoded by the letter: a mismatch with its R1 and R2
        /// bases, or an indel with its base and strand.
        base_type: BaseType,
    },
}

/// Parses an overhang count. An empty overhang has 0 bases.
fn parse_overhang(overhang: &str, tag: &str) -> Result<usize, YcError> {
    if overhang.is_empty() {
        return Ok(0);
    }
    parse_count(overhang, tag)
}

/// Returns the strand from a YC `+` or `-` delimiter.
fn delimiter_strand(delim: u8) -> Strand {
    if delim == b'+' {
        Strand::R1
    } else {
        Strand::R2
    }
}

/// Parses the duplex segment into tokens. A run of digits represents a run of
/// concordant bases, a YC letter represents one discordant base, any other
/// character is an error.
fn parse_duplex(duplex: &str, tag: &str) -> Result<Vec<Token>, YcError> {
    let mut offset = 0;
    duplex
        .as_bytes()
        // Split the segment into groups: a run of digits, or one other byte.
        // The map then turns each group into a token or an error.
        .chunk_by(|byte, next_byte| byte.is_ascii_digit() && next_byte.is_ascii_digit())
        .map(|group| {
            // Where this group starts in `duplex`, for slicing and error
            // messages.
            let start = offset;
            offset += group.len();
            let first = group[0];
            if first.is_ascii_digit() {
                Ok(Token::Concordant(parse_count(&duplex[start..offset], tag)?))
            } else if let Some(base_type) = letter_base_type(first) {
                Ok(Token::Discordant {
                    letter: first,
                    base_type,
                })
            } else {
                Err(YcError::Unparsable(format!(
                    "unexpected character {:?} at duplex offset {start} in {tag:?}",
                    first as char
                )))
            }
        })
        .collect()
}

/// Parses a count in an overhang or the duplex segment.
fn parse_count(count: &str, tag: &str) -> Result<usize, YcError> {
    if !count.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err(YcError::Unparsable(format!(
            "bad count {count:?} in {tag:?}"
        )));
    }
    if count.starts_with('0') {
        return Err(YcError::Unparsable(format!(
            "count {count:?} is zero or has a leading zero in {tag:?}"
        )));
    }
    count
        .parse::<usize>()
        .map_err(|_| YcError::Unparsable(format!("count {count:?} overflows in {tag:?}")))
}

/// Reason a YC tag is malformed or doesn't describe its read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum YcError {
    /// The tag is malformed.
    #[error("YC does not parse: {0}")]
    Unparsable(String),
    /// The tag describes a different number of bases from the read's length.
    #[error("YC expands to {expanded} bases but read has {read} bases")]
    LengthMismatch { expanded: usize, read: usize },
    /// A discordant base in the read is neither of the bases its YC letter
    /// gives for R1 and R2.
    #[error("base {pos} is {} but its YC letter is {}", *.base as char, *.letter as char)]
    BaseMismatch { pos: usize, letter: u8, base: u8 },
}

impl YcError {
    /// Returns a short machine-readable name for the reason.
    pub fn key(&self) -> &'static str {
        match self {
            YcError::Unparsable(_) => "yc_unparsable",
            YcError::LengthMismatch { .. } => "yc_length_mismatch",
            YcError::BaseMismatch { .. } => "yc_base_mismatch",
        }
    }
}

/// Base type of one base of the consensus read, as its YC tag gives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BaseType {
    /// Concordant: R1 and R2 have the same base.
    Concordant,
    /// Simplex tail: only one strand covers this base.
    Simplex,
    /// Discordant (mismatch): R1 and R2 have different bases.
    Mismatch { r1: u8, r2: u8 },
    /// Discordant (indel): only one strand has a base.
    Indel { base: u8, strand: Strand },
}

/// Decodes a YC letter into the discordant base it encodes: a
/// [`BaseType::Mismatch`] with its R1 and R2 bases, or a [`BaseType::Indel`]
/// with its base and strand. Returns `None` for a byte that isn't a YC letter.
/// The letters follow Roche's [discordant base lookup
/// table](https://roche-axelios.gitbook.io/xoos/tutorials/interpreting-sbx-reads/interpreting-sbx-d-reads#discordant-base-lookup-table).
pub fn letter_base_type(letter: u8) -> Option<BaseType> {
    Some(match letter {
        // Base only in R1
        b'I' => BaseType::Indel {
            base: b'A',
            strand: Strand::R1,
        },
        b'P' => BaseType::Indel {
            base: b'C',
            strand: Strand::R1,
        },
        b'J' => BaseType::Indel {
            base: b'G',
            strand: Strand::R1,
        },
        b'X' => BaseType::Indel {
            base: b'T',
            strand: Strand::R1,
        },
        // Base only in R2
        b'L' => BaseType::Indel {
            base: b'A',
            strand: Strand::R2,
        },
        b'Q' => BaseType::Indel {
            base: b'C',
            strand: Strand::R2,
        },
        b'O' => BaseType::Indel {
            base: b'G',
            strand: Strand::R2,
        },
        b'Z' => BaseType::Indel {
            base: b'T',
            strand: Strand::R2,
        },
        // Mismatches between R1 and R2
        b'M' => BaseType::Mismatch { r1: b'A', r2: b'C' },
        b'R' => BaseType::Mismatch { r1: b'A', r2: b'G' },
        b'W' => BaseType::Mismatch { r1: b'A', r2: b'T' },
        b'B' => BaseType::Mismatch { r1: b'C', r2: b'A' },
        b'S' => BaseType::Mismatch { r1: b'C', r2: b'G' },
        b'Y' => BaseType::Mismatch { r1: b'C', r2: b'T' },
        b'D' => BaseType::Mismatch { r1: b'G', r2: b'A' },
        b'V' => BaseType::Mismatch { r1: b'G', r2: b'C' },
        b'K' => BaseType::Mismatch { r1: b'G', r2: b'T' },
        b'H' => BaseType::Mismatch { r1: b'T', r2: b'A' },
        b'E' => BaseType::Mismatch { r1: b'T', r2: b'C' },
        b'F' => BaseType::Mismatch { r1: b'T', r2: b'G' },
        _ => return None,
    })
}
