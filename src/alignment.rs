//! The R1/R2 pairwise alignment of an SBX-D read, rebuilt from its YC tag.
//!
//! An [`Alignment`] holds one [`Op`] per base of the duplex segment: a match
//! (concordant), a mismatch, or a base in only R1 or only R2 (an indel). It
//! also keeps both overhangs: how many simplex tail bases each has, and the
//! strand they come from. The smear moves indels within the duplex ops.
//!
//! [`Alignment::from_read`] rebuilds the alignment from a read and its YC.
//! [`Alignment::to_strands`] rebuilds R1 and R2 from an alignment and a read.

use std::iter::repeat_n;
use std::ops::Range;

use crate::yc::{BaseType, Overhang, Strand, Token, Yc, YcError};

/// Pairwise alignment of one read's R1 and R2.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    /// Simplex tail bases before the duplex segment.
    pub left: Overhang,
    /// One op per base of the duplex segment.
    pub duplex: Vec<Op>,
    /// Simplex tail bases after the duplex segment.
    pub right: Overhang,
}

impl Alignment {
    /// Rebuilds the pairwise alignment of a read from its consensus sequence
    /// and parsed YC tag.
    ///
    /// # Errors
    ///
    /// - [`YcError::LengthMismatch`] if the tag describes a different number of
    ///   bases from the read's length.
    /// - [`YcError::BaseMismatch`] if a discordant base in the read is neither
    ///   of the bases its YC letter gives for R1 and R2.
    pub fn from_read(seq: &[u8], yc: &Yc) -> Result<Alignment, YcError> {
        // Error if the tag doesn't describe every consensus base.
        if yc.len() != seq.len() {
            return Err(YcError::LengthMismatch {
                expanded: yc.len(),
                read: seq.len(),
            });
        }
        let mut duplex = Vec::with_capacity(seq.len() - yc.left.len - yc.right.len);
        // A run of concordant bases gives one match per base; a YC letter
        // (one discordant base) gives one op.
        for token in &yc.duplex {
            match *token {
                Token::Concordant(len) => duplex.extend(repeat_n(Op::Match, len)),
                Token::Discordant { letter, base_type } => {
                    // Position of this letter in the consensus read: after the
                    // left overhang and the duplex ops so far.
                    let pos = yc.left.len + duplex.len();
                    let consensus_base = seq[pos];
                    let op = letter_op(base_type, consensus_base).ok_or(YcError::BaseMismatch {
                        pos,
                        letter,
                        base: consensus_base,
                    })?;
                    duplex.push(op);
                }
            }
        }
        Ok(Alignment {
            left: yc.left,
            duplex,
            right: yc.right,
        })
    }

    /// Returns the positions of the duplex segment in the consensus read,
    /// between the overhangs.
    pub fn duplex_range(&self) -> Range<usize> {
        self.left.len..self.left.len + self.duplex.len()
    }

    /// Returns R1 and R2 with gaps removed. Both are in consensus (R1)
    /// orientation.
    pub fn to_strands(&self, seq: &[u8]) -> (Vec<u8>, Vec<u8>) {
        // `from_read` made the alignment from this read, so the lengths agree.
        debug_assert_eq!(
            seq.len(),
            self.left.len + self.duplex.len() + self.right.len
        );
        let duplex = self.duplex_range();
        let mut r1 = Vec::with_capacity(seq.len());
        let mut r2 = Vec::with_capacity(seq.len());
        // Left overhang: only the strand of the overhang has these bases.
        match self.left.strand {
            Strand::R1 => r1.extend(&seq[..duplex.start]),
            Strand::R2 => r2.extend(&seq[..duplex.start]),
        }
        // Duplex: decode each op into its R1/R2 bases.
        for (op, &base) in self.duplex.iter().zip(&seq[duplex.clone()]) {
            match *op {
                // Concordant base: both strands have the consensus base.
                Op::Match => {
                    r1.push(base);
                    r2.push(base);
                }
                // Mismatch: each strand has its own base, only one is the
                // consensus base.
                Op::Mismatch {
                    r1: r1_base,
                    r2: r2_base,
                } => {
                    r1.push(r1_base);
                    r2.push(r2_base);
                }
                // Indel: only one strand has the base.
                Op::R1Only(r1_base) => r1.push(r1_base),
                Op::R2Only(r2_base) => r2.push(r2_base),
            }
        }
        // Right overhang: only the strand of the overhang has these bases.
        match self.right.strand {
            Strand::R1 => r1.extend(&seq[duplex.end..]),
            Strand::R2 => r2.extend(&seq[duplex.end..]),
        }
        (r1, r2)
    }
}

/// One column of the duplex segment of the R1/R2 pairwise alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// Concordant base: R1 and R2 both have the consensus base.
    Match,
    /// Discordant base (mismatch): R1 and R2 have different bases.
    Mismatch { r1: u8, r2: u8 },
    /// Discordant base (indel): R1 has this base, R2 has a gap.
    R1Only(u8),
    /// Discordant base (indel): R2 has this base, R1 has a gap.
    R2Only(u8),
}

impl Op {
    /// Returns `true` for an indel: a base in only R1 or only R2.
    pub fn is_indel(&self) -> bool {
        matches!(self, Op::R1Only(_) | Op::R2Only(_))
    }
}

/// Returns the op for a YC letter's base type, or `None` if the consensus base
/// is not one of the R1/R2 bases the letter gives.
fn letter_op(base_type: BaseType, consensus_base: u8) -> Option<Op> {
    match base_type {
        // A mismatch fits if the consensus base is its R1 or its R2 base.
        BaseType::Mismatch { r1, r2 } if consensus_base == r1 || consensus_base == r2 => {
            Some(Op::Mismatch { r1, r2 })
        }
        // An indel fits if the consensus base is the indel's base.
        BaseType::Indel {
            base: indel_base,
            strand,
        } if consensus_base == indel_base => Some(match strand {
            Strand::R1 => Op::R1Only(indel_base),
            Strand::R2 => Op::R2Only(indel_base),
        }),
        // A discordant base that doesn't fit gives no op, and `from_read`
        // returns `YcError::BaseMismatch`.
        BaseType::Mismatch { .. } | BaseType::Indel { .. } => None,
        // YC letters never encode concordant or simplex tail bases.
        BaseType::Concordant | BaseType::Simplex => None,
    }
}
