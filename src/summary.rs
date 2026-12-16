//! Summary of a run: the options it used and how many reads were smeared or
//! rejected, written as JSON.
//!
//! [`Summary::new`] starts a summary with all counts at zero.
//! [`Summary::add`] adds one read and the result of smearing it.
//! [`Summary::write_to`] writes the summary as JSON.
//! [`Summary`] displays as the line printed on stderr after a run.
//! [`RejectedByReason`] counts rejected reads by reject reason.

use std::fmt::{self, Display, Formatter};
use std::io::{self, Write};

use serde::Serialize;
use serde_json::to_string_pretty;

use crate::smear::{QualityScores, SmearError};
use crate::yc::YcError;

/// Options and counts of one run. The field order is the JSON key order.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Summary {
    /// Version of sbx-smearer.
    pub version: String,
    /// Input path as given, or `stdin`.
    pub input: String,
    /// Output path as given, or `stdout`.
    pub output: String,
    /// Whether rejected reads were written unchanged (`--lenient`).
    pub lenient: bool,
    /// Quality scores written for each base type, such as `7H&9`.
    pub output_quality_scores: String,
    /// Number of reads.
    pub total_reads: u64,
    /// Number of reads that passed the checks and were smeared, whether or not
    /// any base changed.
    pub smeared_reads: u64,
    /// Number of rejected reads.
    pub rejected_reads: u64,
    /// Number of rejected reads for each reject reason.
    pub rejected_by_reason: RejectedByReason,
    /// Number of bases in all reads.
    pub total_bases: u64,
    /// Number of ambiguous duplex bases in all smeared reads.
    pub ambiguous_duplex_bases: u64,
}

impl Summary {
    /// Returns a summary for a run with these options and no reads.
    pub fn new(input: &str, output: &str, lenient: bool, scores: QualityScores) -> Summary {
        Summary {
            version: env!("CARGO_PKG_VERSION").to_string(),
            input: input.to_string(),
            output: output.to_string(),
            lenient,
            output_quality_scores: scores.to_string(),
            total_reads: 0,
            smeared_reads: 0,
            rejected_reads: 0,
            rejected_by_reason: RejectedByReason::default(),
            total_bases: 0,
            ambiguous_duplex_bases: 0,
        }
    }

    /// Adds one read of `bases` bases and the result of smearing it.
    pub fn add(mut self, bases: usize, smeared: &Result<usize, SmearError>) -> Summary {
        self.total_reads += 1;
        self.total_bases += bases as u64;
        match smeared {
            Ok(ambiguous_bases) => {
                self.smeared_reads += 1;
                self.ambiguous_duplex_bases += *ambiguous_bases as u64;
            }
            Err(error) => {
                self.rejected_reads += 1;
                self.rejected_by_reason.count(error);
            }
        }
        self
    }

    /// Writes the summary as pretty-printed JSON followed by a newline.
    ///
    /// # Errors
    ///
    /// Returns an [`io::Error`] if the writer fails.
    pub fn write_to(&self, writer: &mut dyn Write) -> io::Result<()> {
        let json = to_string_pretty(self)?;
        writeln!(writer, "{json}")
    }
}

impl Display for Summary {
    /// Writes the read counts and the ambiguous duplex bases on one line.
    fn fmt(&self, formatter: &mut Formatter<'_>) -> fmt::Result {
        let Summary {
            total_reads,
            smeared_reads,
            rejected_reads,
            ambiguous_duplex_bases,
            ..
        } = self;
        write!(
            formatter,
            "{total_reads} reads, {smeared_reads} smeared, {rejected_reads} rejected, \
             {ambiguous_duplex_bases} ambiguous duplex bases"
        )
    }
}

/// Number of rejected reads for each reject reason. The field names are the
/// keys of [`SmearError::key`].
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
pub struct RejectedByReason {
    /// The read has no YC tag.
    pub yc_missing: u64,
    /// The YC tag doesn't parse.
    pub yc_unparsable: u64,
    /// The YC tag describes a different number of bases from the read.
    pub yc_length_mismatch: u64,
    /// A discordant base is neither of the bases its YC letter gives.
    pub yc_base_mismatch: u64,
    /// The read has Q24, so Demux 1.2 has already smeared it.
    pub already_smeared: u64,
    /// A quality isn't the one Demux before 1.2 writes for its base type.
    pub quality_mismatch: u64,
}

impl RejectedByReason {
    /// Adds one rejected read to the count for its reject reason.
    fn count(&mut self, error: &SmearError) {
        // Match the variants rather than the keys, so that a new reject reason
        // doesn't compile until it has a count here.
        match error {
            SmearError::YcMissing => self.yc_missing += 1,
            SmearError::Yc(YcError::Unparsable(_)) => self.yc_unparsable += 1,
            SmearError::Yc(YcError::LengthMismatch { .. }) => self.yc_length_mismatch += 1,
            SmearError::Yc(YcError::BaseMismatch { .. }) => self.yc_base_mismatch += 1,
            SmearError::AlreadySmeared { .. } => self.already_smeared += 1,
            SmearError::QualityMismatch { .. } => self.quality_mismatch += 1,
        }
    }
}
