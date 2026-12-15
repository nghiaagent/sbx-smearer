//! Gives SBX-D reads from XOOS Demux before 1.2 the indel smearing behaviour
//! that Demux 1.2 performs with `--ambiguous-topology-quality-mode smear`. See
//! SCOPING.md.
//!
//! [`fastq`] reads and writes FASTQ records.
//! [`yc`] parses the YC tag in a record's header.
//! [`alignment`] rebuilds the R1/R2 pairwise alignment from a read and its YC.
//! [`smear`] performs indel smearing to calculate new quality scores.

pub mod alignment;
pub mod fastq;
pub mod smear;
pub mod yc;
