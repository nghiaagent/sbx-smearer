//! Indel smearing for SBX-D reads from XOOS Demux before 1.2. Indel smearing
//! marks concordant bases at topologically ambiguous indel positions with the
//! ambiguous duplex quality score (Q24).
//!
//! [`fastq`] reads and writes FASTQ records.
//! [`yc`] parses the YC tag in a record's header.
//! [`alignment`] rebuilds the R1/R2 pairwise alignment from a read and its YC.
//! [`smear`] performs indel smearing to calculate new quality scores.

pub mod alignment;
pub mod fastq;
pub mod smear;
pub mod yc;
