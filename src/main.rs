//! The sbx-smearer program: reads a FASTQ of SBX-D reads from Demux before
//! 1.2, smears every read and writes the reads as FASTQ.
//!
//! [`run`] smears every read of the input and returns the run's summary.
//! [`Output`] writes the reads to stdout or, through a temp file, to `OUT`.

use std::borrow::Cow;
use std::fs::{self, File};
use std::io::{BufWriter, IntoInnerError, IsTerminal, Stdout, Write, stdin, stdout};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::{Context, Result, bail};
use clap::{CommandFactory, Parser};
use flate2::Compression;
use flate2::write::GzEncoder;
use tempfile::{Builder, TempPath};

use sbx_smearer::fastq::Record;
use sbx_smearer::smear::{QualityScores, SmearError};
use sbx_smearer::summary::Summary;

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

    // 1. Open the input before the output, so that a missing input leaves
    //    nothing behind.
    let records = Record::open(input).with_context(|| format!("can't open {input_name}"))?;

    // 2. Create the output and summary files before smearing, so that a path
    //    that can't be written stops the run before any read is smeared.
    let mut output = Output::create(output_path)?;
    let summary_path = output.summary_path();
    let mut summary_file = match summary_path.as_deref() {
        Some(path) => Some((path, create_file(path)?)),
        None => None,
    };

    // 3. Smear each read, write it and add it to the summary.
    let summary = records
        .map(|record| -> Result<(Record, Result<usize, SmearError>)> {
            let mut record = record.with_context(|| format!("can't read {input_name}"))?;
            let smeared = record.smear(scores);
            // Strict mode stops at the first rejected read. Lenient mode
            // writes it, and the smear has left it unchanged.
            if let Err(reason) = &smeared
                && !args.lenient
            {
                let name = record.name();
                bail!("read {name} rejected: {reason}");
            }
            Ok((record, smeared))
        })
        .try_fold(
            Summary::new(&input_name, &output_name, args.lenient, scores),
            |summary, read| -> Result<Summary> {
                let (record, smeared) = read?;
                record
                    .write_to(output.writer())
                    .with_context(|| format!("can't write {output_name}"))?;
                Ok(summary.add(record.seq.len(), &smeared))
            },
        )?;

    // 4. Only a run that got this far keeps its output and summary. The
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

/// Returns the name of `path` for messages and the summary: `stream`, such as
/// `stdin`, for `-` and the path otherwise.
fn name<'a>(path: &'a Path, stream: &'a str) -> Cow<'a, str> {
    if path == Path::new("-") {
        Cow::Borrowed(stream)
    } else {
        path.to_string_lossy()
    }
}

/// The output FASTQ: a buffered writer and, when `OUT` is written through a
/// temp file, the temp file that is renamed to `OUT` once the run has
/// succeeded.
struct Output {
    /// Output path as given, `-` for stdout.
    path: PathBuf,
    /// Writer for the FASTQ text.
    writer: Writer,
    /// Temp file next to `OUT`. Dropping it before [`Output::finish`] deletes
    /// the file.
    temp_path: Option<TempPath>,
}

impl Output {
    /// Opens the output FASTQ at `path`, or stdout when `path` is `-`.
    fn create(path: &Path) -> Result<Output> {
        if path == Path::new("-") {
            return Ok(Output {
                path: path.to_path_buf(),
                writer: Writer::Stdout(BufWriter::new(stdout())),
                temp_path: None,
            });
        }
        let (file, temp_path) = create_file(path)?;
        let writer = if path.extension().is_some_and(|extension| extension == "gz") {
            Writer::Gzip(BufWriter::new(GzEncoder::new(file, Compression::default())))
        } else {
            Writer::File(BufWriter::new(file))
        };
        Ok(Output {
            path: path.to_path_buf(),
            writer,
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

    /// Returns the writer for the FASTQ text.
    fn writer(&mut self) -> &mut dyn Write {
        match &mut self.writer {
            Writer::Stdout(writer) => writer,
            Writer::File(writer) => writer,
            Writer::Gzip(writer) => writer,
        }
    }

    /// Flushes the output, writes the gzip trailer and renames the temp file
    /// to `OUT`.
    fn finish(self) -> Result<()> {
        let error_message = || format!("can't write {}", name(&self.path, "stdout"));
        // Dropping a writer would also flush it, but would hide any error.
        match self.writer {
            Writer::Stdout(mut writer) => writer.flush().with_context(error_message)?,
            Writer::File(mut writer) => writer.flush().with_context(error_message)?,
            Writer::Gzip(writer) => {
                let encoder = writer
                    .into_inner()
                    .map_err(IntoInnerError::into_error)
                    .with_context(error_message)?;
                encoder.finish().with_context(error_message)?;
            }
        }
        keep_file(self.temp_path, &self.path)
    }
}

/// Buffered writer for each kind of output.
enum Writer {
    /// Plain FASTQ on stdout.
    Stdout(BufWriter<Stdout>),
    /// Plain FASTQ in a file.
    File(BufWriter<File>),
    /// Gzipped FASTQ in a file.
    Gzip(BufWriter<GzEncoder<File>>),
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
