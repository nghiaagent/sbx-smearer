//! The sbx-smearer program: reads a FASTQ of SBX-D reads from Demux before
//! 1.2, smears every read and writes the reads as FASTQ.
//!
//! A run passes the reads through three stages on separate threads, so that
//! reading, smearing and writing overlap:
//!
//! ```text
//! input -> reader thread -> queue -> workers -> queue -> main thread -> output
//! ```
//!
//! 1. The reader thread reads the input and cuts it into chunks. A chunk is
//!    up to [`CHUNK_READS`] (10,000) consecutive reads: the stages pass reads
//!    on a chunk at a time, not one by one.
//! 2. The workers are the threads that smear. Each takes a whole chunk,
//!    smears its reads, formats them as FASTQ text and, for a `.gz` output,
//!    compresses the text into BGZF blocks. BGZF is gzip cut into blocks
//!    that each decompress on their own. `-t N` starts N workers (1 by
//!    default, at most 32).
//! 3. The main thread writes the smeared chunks in the order they were read
//!    and adds their reads to the summary.
//!
//! Two queues hold the chunks between the stages, each at most
//! [`QUEUE_CHUNKS`] chunks. A full queue makes the stage that fills it wait,
//! so memory stays bounded however large the input. The pariter crate runs
//! the threads and the queues.
//!
//! [`run`] smears every read of the input and returns the run's summary.
//! [`Output`] writes the chunks to stdout or, through a temp file, to `OUT`.
//! [`chunks`] cuts the input's records into chunks for the workers.
//! [`smear_chunk`] smears one chunk and returns it ready to write.

use std::borrow::Cow;
use std::fs::{self, File};
use std::io::{IsTerminal, Write, stdin, stdout};
use std::iter::from_fn;
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use anyhow::{Context, Result, bail};
use clap::{CommandFactory, Parser};
use mimalloc::MiMalloc;
use needletail::errors::ParseError;
use noodles_bgzf::io::Writer as BgzfWriter;
use noodles_bgzf::io::writer::{Builder as BgzfBuilder, CompressionLevel};
use pariter::IteratorExt;
use tempfile::{Builder, TempPath};

use sbx_smearer::fastq::Record;
use sbx_smearer::smear::{QualityScores, SmearError};
use sbx_smearer::summary::Summary;

/// Allocator for the whole program: mimalloc, which made runs on Linux
/// nearly twice as fast.
///
/// The reader thread allocates every read and the workers free it. With
/// glibc malloc on Linux, those threads queue on one lock to do so. mimalloc
/// frees memory from other threads without taking that lock.
#[global_allocator]
static GLOBAL_ALLOCATOR: MiMalloc = MiMalloc;

/// Smear indels in SBX-D reads from Demux before 1.2 to mark topologically
/// ambiguous concordant bases (Q24)
#[derive(Debug, Parser)]
#[command(version)]
struct Args {
    /// Input FASTQ, plain or compressed. Reads stdin when omitted or `-`
    #[arg(value_name = "IN")]
    input: Option<PathBuf>,

    /// Output FASTQ, gzipped if it ends in .gz [default: stdout]. With -o, the
    /// run's summary goes to OUT.summary.json
    #[arg(short, long, value_name = "OUT")]
    output: Option<PathBuf>,

    /// Write rejected reads unchanged instead of stopping at the first one
    #[arg(long)]
    lenient: bool,

    /// Quality scores to write for simplex tail, concordant, discordant and
    /// ambiguous duplex bases, in that order. Rejected reads keep the scores
    /// they came with
    #[arg(long, value_name = "SCORES", default_value_t = QualityScores::DEMUX)]
    output_quality_scores: QualityScores,

    // The help text below is a doc comment, which can't name a constant, so
    // its 32 is QUEUE_CHUNKS written out.
    /// Smear and compress on N threads, at most 32; reading and writing use 2 more
    #[arg(short, long, value_name = "N", default_value = "1", value_parser = parse_threads)]
    threads: NonZero<usize>,
}

/// Parses the number of threads for `-t`.
fn parse_threads(text: &str) -> Result<NonZero<usize>, String> {
    text.parse()
        .map_err(|_| "must be a whole number of at least 1".to_string())
}

/// Runs the program and returns its exit code.
fn main() -> ExitCode {
    let args = Args::parse();
    // Without IN the reads come from stdin. At a terminal nobody is piping
    // them in, so show the help instead of waiting for input.
    if args.input.is_none() && stdin().is_terminal() {
        eprint!("{}", Args::command().render_help());
        return ExitCode::from(2);
    }
    match run(&args) {
        Ok(summary) => {
            eprintln!("sbx-smearer: {summary}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("sbx-smearer: {error:#}");
            ExitCode::FAILURE
        }
    }
}

/// Smears every read of the input FASTQ, writes it to the output FASTQ and
/// returns the summary of the run.
fn run(args: &Args) -> Result<Summary> {
    let input = args.input.as_deref().unwrap_or(Path::new("-"));
    let output_path = args.output.as_deref().unwrap_or(Path::new("-"));
    let input_name = name(input, "stdin");
    let output_name = name(output_path, "stdout");
    let scores = args.output_quality_scores;

    // 1. Work out the number of workers: one for each thread asked for, but
    //    at most QUEUE_CHUNKS, the most chunks the workers can have at once.
    //    Say so when that is fewer than asked for.
    let workers = args.threads.get().min(QUEUE_CHUNKS);
    if workers < args.threads.get() {
        eprintln!(
            "sbx-smearer: -t {}: only {QUEUE_CHUNKS} workers are used",
            args.threads
        );
    }

    // 2. Open the input before the output, so that a missing input leaves
    //    nothing behind.
    let records = Record::open(input).with_context(|| format!("can't open {input_name}"))?;

    // 3. Create the output and summary files before smearing, so that a path
    //    that can't be written stops the run before any read is smeared.
    let mut output = Output::create(output_path)?;
    let format = output.format;
    let summary_path = output.summary_path();
    let mut summary_file = match summary_path.as_deref() {
        Some(path) => Some((path, create_file(path)?)),
        None => None,
    };

    // 4. Run the three stages from the module doc, with this thread as the
    //    main thread. pariter hands back the smeared chunks in input order.
    //    So the reads are written in input order, and the error that ends a
    //    failed run is the first in the input.
    let stop = AtomicBool::new(false);
    let summary = thread::scope(|scope| {
        let mut smeared_chunks = chunks(records, &stop)
            .readahead_scoped_custom(scope, |options| options.buffer_size(QUEUE_CHUNKS))
            .parallel_map_scoped_custom(
                scope,
                |options| options.threads(workers).buffer_size(QUEUE_CHUNKS),
                |chunk| smear_chunk(chunk, &input_name, args, format),
            );
        let summary = smeared_chunks.try_fold(
            Summary::new(&input_name, &output_name, args.lenient, scores),
            |summary, smeared| -> Result<Summary> {
                let smeared = smeared?;
                output.write_chunk(&smeared.bytes)?;
                Ok(smeared
                    .reads
                    .iter()
                    .fold(summary, |summary, (bases, result)| {
                        summary.add(*bases, result)
                    }))
            },
        );
        // The stop flag ends the reader thread after the chunk it is reading.
        // Otherwise pariter's reader thread reads until `chunks` ends, even
        // once nothing takes its chunks, and the scope waits for that thread.
        // So without the flag, a run that fails in its first chunk would
        // still read the whole input before it stopped.
        stop.store(true, Ordering::Relaxed);
        summary
    })?;

    // 5. Only a run that got this far keeps its output and summary. The
    //    summary is written before OUT is renamed, so that a summary that
    //    can't be written leaves neither file.
    if let Some((path, (file, _))) = &mut summary_file {
        summary
            .write_to(file)
            .with_context(|| format!("can't write {}", path.display()))?;
    }
    output.finish()?;
    if let Some((path, (_, temp_path))) = summary_file {
        keep_file(temp_path, path)?;
    }
    Ok(summary)
}

/// How many chunks each of the run's two queues can hold.
///
/// - Between the reader thread and the workers: chunks that are read and not
///   yet handed to a worker.
/// - Between the workers and the main thread: chunks that are handed to the
///   workers and not yet written, being smeared or waiting to be written.
///
/// A full queue makes the thread that fills it wait. So a run holds at most
/// about 65 chunks in memory: two full queues and the chunk being read.
///
/// 32 is also the most workers a run starts. Only 32 chunks can be with the
/// workers at once, so a 33rd worker would never get a chunk.
const QUEUE_CHUNKS: usize = 32;

/// Returns the name of `path` for messages and the summary: `stream`, such as
/// `stdin`, for `-` and the path otherwise.
fn name<'a>(path: &'a Path, stream: &'a str) -> Cow<'a, str> {
    if path == Path::new("-") {
        Cow::Borrowed(stream)
    } else {
        path.to_string_lossy()
    }
}

/// The output FASTQ, which the main thread writes a chunk at a time.
///
/// A file output goes to a temp file next to `OUT`, and the temp file is
/// renamed to `OUT` once the run has succeeded. So a failed run leaves `OUT`
/// as it was. Stdout and outputs that aren't regular files, such as devices
/// and named pipes, are written directly (see [`create_file`]).
struct Output {
    /// Output path as given, `-` for stdout.
    path: PathBuf,
    /// Stdout or the file. Each chunk is written in one call, so the writer
    /// needs no buffer of its own.
    writer: Box<dyn Write>,
    /// Plain FASTQ or BGZF, from whether `OUT` ends in `.gz`. Tells the
    /// workers whether to compress, and [`Output::finish`] whether to write
    /// the BGZF end-of-file block.
    format: Format,
    /// Temp file next to `OUT`. Dropping it before [`Output::finish`] deletes
    /// the file.
    temp_path: Option<TempPath>,
}

impl Output {
    /// Opens the output FASTQ at `path`, or stdout when `path` is `-`.
    fn create(path: &Path) -> Result<Output> {
        let format = if path.extension().is_some_and(|extension| extension == "gz") {
            Format::Gzip
        } else {
            Format::Plain
        };
        if path == Path::new("-") {
            return Ok(Output {
                path: path.to_path_buf(),
                writer: Box::new(stdout()),
                format,
                temp_path: None,
            });
        }
        let (file, temp_path) = create_file(path)?;
        Ok(Output {
            path: path.to_path_buf(),
            writer: Box::new(file),
            format,
            temp_path,
        })
    }

    /// Returns the path of the summary for an output written through a temp
    /// file: `OUT` with `.summary.json` added to its file name. Stdout and
    /// outputs that aren't regular files, such as devices and named pipes,
    /// are written directly and get no summary, because a run that pipes its
    /// reads to stdout should leave no files behind.
    fn summary_path(&self) -> Option<PathBuf> {
        self.temp_path.as_ref()?;
        let mut path = self.path.as_os_str().to_os_string();
        path.push(".summary.json");
        Some(PathBuf::from(path))
    }

    /// Writes the bytes of one smeared chunk.
    ///
    /// The main thread calls this for the chunks in input order.
    fn write_chunk(&mut self, bytes: &[u8]) -> Result<()> {
        self.writer
            .write_all(bytes)
            .with_context(|| format!("can't write {}", name(&self.path, "stdout")))
    }

    /// Completes the output once every chunk is written.
    ///
    /// 1. For a `.gz` output, writes the BGZF end-of-file block.
    /// 2. Flushes the writer.
    /// 3. Renames the temp file to `OUT`, if there is one.
    fn finish(mut self) -> Result<()> {
        let error_message = || format!("can't write {}", name(&self.path, "stdout"));
        // Finishing an empty BGZF writer writes only the end-of-file block.
        // noodles-bgzf keeps the block's bytes private, so this is the way to
        // write it. Without the block, readers take the file as cut short.
        if self.format == Format::Gzip {
            BgzfWriter::new(&mut self.writer)
                .finish()
                .with_context(error_message)?;
        }
        // The flush writes any bytes still held in a buffer, such as stdout's.
        // Here a write error still fails the run; later it would go unseen.
        self.writer.flush().with_context(error_message)?;
        keep_file(self.temp_path, &self.path)
    }
}

/// How the output stores its FASTQ: as plain text, or compressed when `OUT`
/// ends in `.gz`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    /// Plain FASTQ text, for stdout and any `OUT` that doesn't end in `.gz`.
    Plain,
    /// FASTQ text compressed into BGZF blocks, for an `OUT` that ends in
    /// `.gz`.
    Gzip,
}

/// Creates the file to write for `path`, which should appear only once the
/// run has succeeded. Returns the file and, when the file is a temp file next
/// to `path`, its temp path for [`keep_file`].
fn create_file(path: &Path) -> Result<(File, Option<TempPath>)> {
    let error_message = || format!("can't create {}", path.display());
    let existing = fs::metadata(path);
    // /dev holds devices and links to open files, such as /dev/stdout and
    // /dev/fd/1, and no temp file can be made there. Elsewhere a rename would
    // replace a device or named pipe with a regular file. So write to these
    // directly.
    if path.starts_with("/dev") || existing.as_ref().is_ok_and(|metadata| !metadata.is_file()) {
        return Ok((File::create(path).with_context(error_message)?, None));
    }
    // Same folder as `path`, so the rename stays on one file system. A run
    // killed by a signal leaves the temp file behind, so it is named after
    // `path` and not hidden.
    let folder = path.parent().unwrap_or(Path::new("."));
    let mut prefix = path.file_name().unwrap_or_default().to_os_string();
    prefix.push(".");
    // Unlike tempfile_in, make_in returns the I/O error without the temp
    // file's path.
    let (file, temp_path) = Builder::new()
        .prefix(&prefix)
        .suffix(".tmp")
        .make_in(folder, |temp_path| File::create_new(temp_path))
        .with_context(error_message)?
        .into_parts();
    // File::create_new makes the file with mode 0o666 less the umask, as
    // File::create does. An existing file keeps its own mode.
    if let Ok(metadata) = existing {
        file.set_permissions(metadata.permissions())
            .with_context(error_message)?;
    }
    Ok((file, Some(temp_path)))
}

/// Renames the temp file from [`create_file`], if there is one, to `path`.
fn keep_file(temp_path: Option<TempPath>, path: &Path) -> Result<()> {
    let Some(temp_path) = temp_path else {
        return Ok(());
    };
    // tempfile's error shows the I/O error in its message and again as its
    // source, so keep only the I/O error.
    temp_path
        .persist(path)
        .map_err(|error| error.error)
        .with_context(|| format!("can't rename temp file to {}", path.display()))
}

/// Returns the records in chunks of [`CHUNK_READS`] reads, for the reader
/// thread to queue.
///
/// The chunks end before the input does in two cases:
///
/// - after the chunk with the first record that doesn't parse, which is that
///   chunk's last record (see [`read_chunk`]);
/// - once `stop` is set: [`run`] sets it when it stops taking chunks, which
///   matters only when the run has failed.
fn chunks(
    mut records: impl Iterator<Item = Result<Record, ParseError>>,
    stop: &AtomicBool,
) -> impl Iterator<Item = Chunk> {
    let mut unparsable = false;
    from_fn(move || {
        // The chunks end after a record that doesn't parse, because
        // needletail 0.7.4 panics if asked for another record. They also end
        // once `stop` is set, because pariter's reader thread would otherwise
        // keep asking for chunks to the end of the input.
        if unparsable || stop.load(Ordering::Relaxed) {
            return None;
        }
        let chunk = read_chunk(&mut records)?;
        unparsable = chunk.last().is_some_and(Result::is_err);
        Some(chunk)
    })
}

/// The reads of one chunk, as needletail returned them.
///
/// A read that doesn't parse stays in the chunk as its parse error, and the
/// worker that smears the chunk fails on it.
type Chunk = Vec<Result<Record, ParseError>>;

/// Returns the next chunk, of up to [`CHUNK_READS`] records, or `None` at the
/// end of the input.
///
/// A record that doesn't parse ends the chunk early, as its last record.
fn read_chunk(records: &mut impl Iterator<Item = Result<Record, ParseError>>) -> Option<Chunk> {
    let mut chunk = Vec::with_capacity(CHUNK_READS);
    for record in records {
        // A record that doesn't parse ends the chunk, and `chunks` then asks
        // for no more: needletail's reader isn't meant to be read past one.
        let unparsable = record.is_err();
        chunk.push(record);
        if unparsable || chunk.len() == CHUNK_READS {
            break;
        }
    }
    (!chunk.is_empty()).then_some(chunk)
}

/// Number of reads in a chunk. The last chunk may hold fewer.
///
/// A worker goes to a queue once per chunk, so with 10,000 reads to a chunk
/// the queues cost little. A run holds at most about 65 chunks, about
/// 650,000 reads, which is few enough to keep in memory.
const CHUNK_READS: usize = 10_000;

/// Smears the reads of one chunk, in input order, and returns the chunk ready
/// for the main thread: the bytes to write and each read's smear result.
///
/// Each worker runs this on the chunks it takes. The bytes are FASTQ text,
/// compressed into BGZF blocks for a `.gz` output.
///
/// Fails at the chunk's first read that doesn't parse or, in strict mode, is
/// rejected.
fn smear_chunk(
    chunk: Chunk,
    input_name: &str,
    args: &Args,
    format: Format,
) -> Result<SmearedChunk> {
    let mut records = Vec::with_capacity(chunk.len());
    let mut reads = Vec::with_capacity(chunk.len());
    for record in chunk {
        let (record, smeared) = smear_read(record, input_name, args)?;
        reads.push((record.seq.len(), smeared));
        records.push(record);
    }
    // Size the text before writing it, so that it is allocated once. A FASTQ
    // record is its header, sequence and qualities, plus 6 bytes: `@`, `+`
    // and four newlines.
    let text_len = records
        .iter()
        .map(|record| record.header.len() + record.seq.len() + record.qual.len() + 6)
        .sum();
    let mut text = Vec::with_capacity(text_len);
    for record in &records {
        record.write_to(&mut text)?;
    }
    // Free the records before compressing: the text holds the reads now, and
    // keeping both would hold the chunk twice in memory.
    drop(records);
    let bytes = match format {
        Format::Plain => text,
        Format::Gzip => gzip(&text)?,
    };
    Ok(SmearedChunk { bytes, reads })
}

/// One chunk after a worker has smeared it, ready for the main thread.
struct SmearedChunk {
    /// Bytes to write for the chunk's reads: FASTQ text, or BGZF blocks for a
    /// `.gz` output.
    bytes: Vec<u8>,
    /// Each read's number of bases and smear result, in input order, for
    /// [`Summary::add`].
    reads: Vec<(usize, Result<usize, SmearError>)>,
}

/// Smears one read and returns it with the result of the smear.
///
/// Fails if the read doesn't parse or, in strict mode, is rejected.
fn smear_read(
    record: Result<Record, ParseError>,
    input_name: &str,
    args: &Args,
) -> Result<(Record, Result<usize, SmearError>)> {
    let mut record = record.with_context(|| format!("can't read {input_name}"))?;
    let smeared = record.smear(args.output_quality_scores);
    // In strict mode a rejected read stops the run. In lenient mode it is
    // written as it came, because the smear leaves a rejected read unchanged.
    if let Err(reason) = &smeared
        && !args.lenient
    {
        let name = record.name();
        bail!("read {name} rejected: {reason}");
    }
    Ok((record, smeared))
}

/// Compresses one chunk's FASTQ text into BGZF blocks.
///
/// BGZF is gzip cut into blocks that each decompress on their own. So each
/// worker can compress its own chunk, and the main thread can write the
/// chunks' blocks one after another into one `.gz` file.
///
/// The blocks depend only on the text, so every `-t` writes the same bytes.
fn gzip(text: &[u8]) -> Result<Vec<u8>> {
    let mut writer = BgzfBuilder::default()
        .set_compression_level(GZIP_LEVEL)
        .build_from_writer(Vec::new());
    writer.write_all(text)?;
    // flush writes out the chunk's last block. finish would also add an
    // end-of-file block, which belongs only once, at the end of the file
    // (see Output::finish).
    writer.flush()?;
    Ok(writer.into_inner())
}

/// Compression level for a `.gz` output: level 1.
///
/// Compressing takes most of the CPU time of a `.gz` run. Compared with the
/// default, level 6, level 1 takes about 0.4 of the time for a file about 7%
/// larger. The output is an intermediate file that goes straight into
/// mapping, so the time matters more than the size.
const GZIP_LEVEL: CompressionLevel = CompressionLevel::FAST;
