//! FASTQ reading and writing for SBX-D reads.
//!
//! needletail is used for parsing: it opens a file or stdin, detects compressed
//! input (gzip, bzip2, xz, zstd). Recoreds are copied into an owned [`Record`].
//! Owned records can be collected into chunks and smeared in parallel.
//!
//! A [`Record`] keeps the header (including the YC tag and other comment
//! fields) unchanged.
//!
//! [`Record::open`] opens a FASTQ file or stdin and returns its records.
//! [`Record::name`] returns the read name from the header.
//! [`Record::yc`] returns the YC tag from the header.
//! [`Record::write_to`] writes the record back out.

use std::borrow::Cow;
use std::io::Write;
use std::iter::from_fn;
use std::path::Path;
use std::str::from_utf8;

use needletail::errors::{ErrorPosition, ParseError};
use needletail::parser::{Format, LineEnding, SequenceRecord, write_fastq};
use needletail::{FastxReader, parse_fastx_file, parse_fastx_stdin};

/// One FASTQ record, owned.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    /// Header line: read name and comment fields such as the YC tag.
    pub header: Vec<u8>,
    /// Consensus sequence.
    pub seq: Vec<u8>,
    /// Qualities, one phred+33 character per base.
    pub qual: Vec<u8>,
}

impl Record {
    /// Opens a FASTQ file, or stdin when `path` is `-`, and returns its
    /// records in order.
    ///
    /// # Errors
    ///
    /// Returns needletail's [`ParseError`] if the input can't be opened or is
    /// empty. A record that doesn't parse is an `Err` item of the iterator.
    pub fn open(
        path: &Path,
    ) -> Result<impl Iterator<Item = Result<Record, ParseError>>, ParseError> {
        let reader = if path == Path::new("-") {
            parse_fastx_stdin()?
        } else {
            parse_fastx_file(path)?
        };
        Ok(Record::parse_reader(reader))
    }

    /// Returns the records of a needletail reader as owned [`Record`]s.
    fn parse_reader(
        mut reader: Box<dyn FastxReader>,
    ) -> impl Iterator<Item = Result<Record, ParseError>> {
        from_fn(move || {
            reader
                .next()
                .map(|record| record.and_then(Record::try_from))
        })
    }

    /// Returns the read name: the header up to the first TAB or space. Bytes
    /// that aren't UTF-8 become U+FFFD.
    pub fn name(&self) -> Cow<'_, str> {
        String::from_utf8_lossy(self.fields().next().unwrap_or_default())
    }

    /// Returns the YC tag: the text after `YC:Z:` in a comment field. Returns
    /// `None` if there is no such field or its text isn't UTF-8.
    pub fn yc(&self) -> Option<&str> {
        let value = self
            .fields()
            .skip(1)
            .find_map(|field| field.strip_prefix(b"YC:Z:"))?;
        from_utf8(value).ok()
    }

    /// Returns the fields of the header, split at each TAB or space.
    fn fields(&self) -> impl Iterator<Item = &[u8]> {
        self.header.split(|&byte| byte == b'\t' || byte == b' ')
    }

    /// Writes the record as four FASTQ lines with Unix line endings.
    ///
    /// # Errors
    ///
    /// Returns needletail's [`ParseError`] if the writer fails.
    pub fn write_to(&self, writer: &mut dyn Write) -> Result<(), ParseError> {
        write_fastq(
            &self.header,
            &self.seq,
            Some(&self.qual),
            writer,
            LineEnding::Unix,
        )
    }
}

impl TryFrom<SequenceRecord<'_>> for Record {
    type Error = ParseError;

    /// Copies a needletail record into a [`Record`]. Rejects FASTA records
    /// because they have no qualities.
    fn try_from(record: SequenceRecord<'_>) -> Result<Record, ParseError> {
        let Some(qual) = record.qual() else {
            let position = ErrorPosition {
                line: record.start_line_number(),
                id: None,
            };
            return Err(ParseError::new_invalid_start(b'>', position, Format::Fastq));
        };
        Ok(Record {
            header: record.id().to_vec(),
            seq: record.raw_seq().to_vec(),
            qual: qual.to_vec(),
        })
    }
}
