//! Indel smearing on SBX-D R1/R2 pairwise alignment.
//!
//! Based on the reference procedure from the [Demux
//! appendix](https://roche-axelios.gitbook.io/xoos/analysis-tools/demux/appendix#reference-procedure):
//! a grouping pass to the left (start of alignment), then a marking pass to
//! the right (end of alignment). The grouping pass moves each indel block
//! left, one swap at a time, for as long as the swap leaves the consensus
//! unchanged. The marking pass moves the blocks back right in the same way
//! and marks every position its swaps touch.
//!
//! Swaps are checked against the consensus only. An indel can therefore cross
//! a mismatch, which changes the R1 and R2 sequences even though the
//! consensus stays the same. Demux 1.2 does this too: on appendix example 2
//! it moves the `R` mismatch exactly as here.
//!
//! Only the qualities change. The passes move indels on a copy of the
//! alignment, so the read keeps its sequence, YC tag and discordant bases.
//! Demux 1.2 also writes the moved indels back; this crate doesn't. Only the
//! duplex segment is smeared, so simplex tail bases keep their quality.
//!
//! [`Record::smear`] checks a record's qualities, then smears it in place.
//! [`Alignment::smear`] returns the new qualities for a rebuilt alignment.
//! [`Alignment::ambiguity_mask`] marks the positions an indel could occupy.
//! [`QualityScores`] holds the quality score written for each base type.

use std::fmt::{self, Display, Formatter};
use std::iter::repeat_n;
use std::str::FromStr;

use thiserror::Error;

use crate::alignment::{Alignment, Op};
use crate::fastq::Record;
use crate::yc::{Yc, YcError};

impl Record {
    /// Smears the qualities of this read in place and returns the number of
    /// ambiguous duplex bases.
    ///
    /// First, the read is checked for presence of a correctly formed YC tag and
    /// base quality scores. Smearing is only performed on passing reads.
    ///
    /// # Errors
    ///
    /// - [`SmearError::YcMissing`] if the header has no YC tag.
    /// - [`SmearError::Yc`] if the tag doesn't parse or doesn't describe this
    ///   read.
    /// - [`SmearError::AlreadySmeared`] if a quality is already Q24.
    /// - [`SmearError::QualityMismatch`] if a quality does not match its base
    ///   type.
    pub fn smear(&mut self, scores: QualityScores) -> Result<usize, SmearError> {
        // Rebuild the R1/R2 alignment from the YC tag in the header.
        let tag = self.yc().ok_or(SmearError::YcMissing)?;
        let alignment = Alignment::from_read(&self.seq, &Yc::parse(tag)?)?;
        // Reject a read whose qualities aren't those written by Demux before
        // 1.2.
        alignment.check_qualities(&self.qual)?;
        // Replace only the qualities; the header and sequence stay as read.
        let smeared = alignment.smear(&self.seq, scores);
        self.qual = smeared.qual;
        Ok(smeared.ambiguous_bases)
    }
}

impl Alignment {
    /// Checks that the read's qualities are those written by Demux before 1.2.
    ///
    /// # Errors
    ///
    /// - [`SmearError::AlreadySmeared`] at the first Q24.
    /// - [`SmearError::QualityMismatch`] at the first base whose quality isn't
    ///   the default for its base type.
    fn check_qualities(&self, qual: &[u8]) -> Result<(), SmearError> {
        let demux = QualityScores::DEMUX;
        // Demux before 1.2 never writes Q24, so a Q24 means Demux 1.2 has
        // already smeared the read.
        if let Some(pos) = qual.iter().position(|&quality| quality == demux.ambiguous) {
            return Err(SmearError::AlreadySmeared { pos });
        }
        // Build the qualities Demux before 1.2 writes for this read: with
        // nothing marked, each base gets the default quality score for its
        // type. This is the function that writes the output, so the check and
        // the output follow the same rule.
        let unmarked = vec![false; qual.len()];
        let expected = self.qualities(&unmarked, demux);
        match qual
            .iter()
            .zip(&expected)
            .position(|(quality, want)| quality != want)
        {
            Some(pos) => Err(SmearError::QualityMismatch {
                pos,
                expected: expected[pos],
                quality: qual[pos],
            }),
            None => Ok(()),
        }
    }

    /// Returns the smeared qualities of a read and the number of ambiguous
    /// duplex bases. Concordant bases that could be occupied by an indel
    /// without changing the consensus become ambiguous duplex bases.
    ///
    /// The passes group indel blocks left, then mark right following the
    /// reference procedure from the [Demux appendix](https://roche-axelios.gitbook.io/xoos/analysis-tools/demux/appendix#reference-procedure).
    pub fn smear(&self, seq: &[u8], scores: QualityScores) -> Smeared {
        // Mark the positions an indel could occupy.
        let mask = self.ambiguity_mask(seq);
        // Count the marked concordant bases. The mask also marks indels,
        // but they are discordant, keep their quality and aren't counted.
        let ambiguous_bases = self
            .duplex
            .iter()
            .zip(&mask[self.duplex_range()])
            .filter(|&(op, &marked)| marked && *op == Op::Match)
            .count();
        Smeared {
            qual: self.qualities(&mask, scores),
            ambiguous_bases,
        }
    }

    /// Returns the ambiguity mask: for each base of the read, whether an indel
    /// could sit there without changing the consensus. Marked concordant bases
    /// become ambiguous duplex bases. Overhang positions are always `false`.
    pub fn ambiguity_mask(&self, seq: &[u8]) -> Vec<bool> {
        // Only the duplex segment has indels to move.
        let range = self.duplex_range();
        let consensus = &seq[range.clone()];
        // The passes move indels on a copy; this alignment is left as it is.
        let mut ops = self.duplex.clone();
        // 1. Grouping pass: move each indel block as far left as the consensus
        //    allows. Nothing is marked yet.
        Alignment::sweep(consensus, &mut ops, Direction::Left, false);
        // 2. Marking pass: move the blocks back right, marking every position a
        //    swap touches.
        let duplex_mask = Alignment::sweep(consensus, &mut ops, Direction::Right, true);
        // Place the duplex mask in a mask over the whole read.
        let mut mask = vec![false; seq.len()];
        mask[range].copy_from_slice(&duplex_mask);
        mask
    }

    /// Runs one pass over the duplex ops. Each indel block moves one base at a
    /// time in `direction`, until a different consensus base stops it.
    ///
    /// For example, the grouping pass on consensus `ACCCT`, with an indel (`I`)
    /// at position 3 and other ops shown as `=`:
    ///
    /// ```text
    /// consensus  A C C C T
    /// start      = = = I =
    /// pos 2      = = I = =   C at 2 equals C at 3: swap
    /// pos 1      = I = = =   C at 1 equals C at 2: swap
    /// pos 0      = I = = =   A at 0 differs from C at 1: stop
    /// ```
    ///
    /// The marking pass then moves the indel back right to position 3, where
    /// the `T` stops it. With `mark`, the pass returns every position a swap
    /// touched (here 1, 2 and 3).
    fn sweep(consensus: &[u8], ops: &mut [Op], direction: Direction, mark: bool) -> Vec<bool> {
        let len = ops.len();
        debug_assert_eq!(consensus.len(), len);
        let mut mask = vec![false; len];
        // Number of indels in the block being moved; 0 when there is none.
        let mut block = 0usize;
        // Walk right to left for the grouping pass, left to right for the
        // marking pass.
        let positions: Box<dyn Iterator<Item = usize>> = match direction {
            Direction::Left => Box::new((0..len).rev()),
            Direction::Right => Box::new(0..len),
        };
        for pos in positions {
            if ops[pos].is_indel() {
                // An indel starts an indel block, or extends the current block.
                block += 1;
            } else if block > 0 {
                // This base is next to the block. Swapping it with the block's
                // farthest indel moves the block one step towards it:
                // `= I I` becomes `I I =`.
                let swap_pos = match direction {
                    Direction::Left => pos + block,
                    Direction::Right => pos - block,
                };
                // The swap moves this base to `swap_pos`. The consensus stays
                // the same only if it already has this base there.
                if consensus[pos] == consensus[swap_pos] {
                    // The indel could sit at either position, mark both.
                    if mark {
                        mask[pos] = true;
                        mask[swap_pos] = true;
                    }
                    ops.swap(pos, swap_pos);
                } else {
                    // A different base stops the block. Drop it; the next indel
                    // starts a new block.
                    block = 0;
                }
            }
        }
        mask
    }

    /// Returns the quality of each base for an ambiguity mask. Simplex tail and
    /// discordant bases keep their quality score even where the mask is set.
    fn qualities(&self, mask: &[bool], scores: QualityScores) -> Vec<u8> {
        let left = repeat_n(scores.simplex, self.left.len);
        let duplex =
            self.duplex
                .iter()
                .zip(&mask[self.duplex_range()])
                .map(|(op, &marked)| match op {
                    // The smear: a marked concordant base becomes ambiguous
                    // duplex.
                    Op::Match if marked => scores.ambiguous,
                    Op::Match => scores.concordant,
                    // Discordant bases stay discordant, marked or not.
                    Op::Mismatch { .. } | Op::R1Only(_) | Op::R2Only(_) => scores.discordant,
                });
        let right = repeat_n(scores.simplex, self.right.len);
        left.chain(duplex).chain(right).collect()
    }
}

/// New qualities for one read and the number of ambiguous duplex bases.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Smeared {
    /// New qualities, one per base of the read.
    pub qual: Vec<u8>,
    /// Number of ambiguous duplex bases.
    pub ambiguous_bases: usize,
}

/// The quality score written for each base type, as phred+33 characters. The
/// fields are in the order of Demux 1.2's `--quality-score-overrides`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QualityScores {
    /// Simplex tail bases.
    pub simplex: u8,
    /// Concordant bases.
    pub concordant: u8,
    /// Discordant bases.
    pub discordant: u8,
    /// Ambiguous duplex bases.
    pub ambiguous: u8,
}

impl QualityScores {
    /// The quality scores Demux writes by default: `7H&9`.
    pub const DEMUX: QualityScores = QualityScores {
        simplex: b'7',
        concordant: b'H',
        discordant: b'&',
        ambiguous: b'9',
    };
}

impl Default for QualityScores {
    fn default() -> QualityScores {
        QualityScores::DEMUX
    }
}

impl FromStr for QualityScores {
    type Err = String;

    /// Parses 4 phred+33 characters (`!` to `~`) in the order of the fields.
    fn from_str(text: &str) -> Result<QualityScores, String> {
        let bytes = text.as_bytes();
        if bytes.len() != 4 || !bytes.iter().all(|byte| (b'!'..=b'~').contains(byte)) {
            return Err(format!(
                "output quality scores must be 4 characters from '!' to '~', got {text:?}"
            ));
        }
        Ok(QualityScores {
            simplex: bytes[0],
            concordant: bytes[1],
            discordant: bytes[2],
            ambiguous: bytes[3],
        })
    }
}

impl Display for QualityScores {
    /// Writes the 4 characters in the order of the fields.
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{}{}{}{}",
            self.simplex as char,
            self.concordant as char,
            self.discordant as char,
            self.ambiguous as char
        )
    }
}

/// Reason [`Record::smear`] rejects a read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum SmearError {
    /// The read has no YC tag.
    #[error("no YC tag")]
    YcMissing,
    /// The YC tag is malformed or doesn't describe the read.
    #[error(transparent)]
    Yc(#[from] YcError),
    /// A base has Q24, so Demux 1.2 has already smeared the read.
    #[error("read already has base qualities for ambiguous duplex bases (Q24 at base {pos})")]
    AlreadySmeared { pos: usize },
    /// A base's quality isn't the one Demux before 1.2 writes for its base
    /// type.
    #[error("base {pos} has quality {} but its base type has quality {}", *.quality as char, *.expected as char)]
    QualityMismatch {
        pos: usize,
        expected: u8,
        quality: u8,
    },
}

impl SmearError {
    /// Returns a short machine-readable name for the reason.
    pub fn key(&self) -> &'static str {
        match self {
            SmearError::YcMissing => "yc_missing",
            SmearError::Yc(error) => error.key(),
            SmearError::AlreadySmeared { .. } => "already_smeared",
            SmearError::QualityMismatch { .. } => "quality_mismatch",
        }
    }
}

/// Direction a pass moves indel blocks in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Direction {
    Left,
    Right,
}
