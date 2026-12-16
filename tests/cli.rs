//! Tests for the sbx-smearer program in `src/main.rs`, run as a command on
//! small made-up FASTQ files.
//!
//! The tests run in this order: successful runs, failed runs (truncated gzip
//! inputs among them), the summary, `--lenient` on the program's own output,
//! the permissions of `OUT`, outputs that aren't regular files, `-t` values,
//! runs with `-t` on more reads than one chunk, runs on a stdin that stays
//! open, then a strict run on the HG002 reads when they are present.

use std::env;
use std::fs::{self, read_dir};
#[cfg(unix)]
use std::fs::{File, Permissions};
use std::io::{Read, Write};
#[cfg(unix)]
use std::os::unix::fs::{PermissionsExt, symlink};
use std::path::{Path, PathBuf};
#[cfg(unix)]
use std::process::{Child, ExitStatus};
use std::process::{Command, Output, Stdio};
#[cfg(unix)]
use std::thread::{sleep, spawn};
#[cfg(unix)]
use std::time::{Duration, Instant};

use noodles_bgzf::io::Reader as BgzfReader;
use sbx_smearer::fastq::Record;
use serde_json::{Value, from_str, json};
use tempfile::tempdir;

// Successful runs

/// Checks the exit code, output FASTQ and stderr line of each successful run,
/// and that only a `.gz` output is gzipped.
#[test]
fn successful_runs_match_expected() {
    let cases = successful_run_cases();
    // Run the program on each input.
    let runs: Vec<SuccessfulRun> = cases.iter().map(run_successful_case).collect();
    // Runs should exit 0 and write the expected reads and stderr line.
    let expected: Vec<SuccessfulRun> = cases
        .iter()
        .map(|case| SuccessfulRun {
            code: Some(0),
            gzipped: case.output.is_some_and(|name| name.ends_with(".gz")),
            fastq: fastq(&case.expected),
            stderr: case.stderr.to_string(),
        })
        .collect();
    assert_eq!(runs, expected);
}

/// A successful run: the reads given to the program and what it should
/// write.
struct SuccessfulRunCase {
    /// Options, without `-o` and IN.
    options: &'static [&'static str],
    /// Where the program reads the input from.
    input: Input,
    /// Output file name for `-o`, or `None` for stdout.
    output: Option<&'static str>,
    /// Input reads.
    reads: Vec<FastqRead>,
    /// Expected output reads.
    expected: Vec<FastqRead>,
    /// Expected stderr.
    stderr: &'static str,
}

/// Where the program reads the input from.
enum Input {
    /// The file `in.fastq`, given as IN.
    File,
    /// Stdin, with IN omitted.
    Stdin,
}

/// Returns successful runs with the reads and stderr line each should write.
fn successful_run_cases() -> Vec<SuccessfulRunCase> {
    vec![
        // File in, plain file out.
        SuccessfulRunCase {
            options: &[],
            input: Input::File,
            output: Some("out.fastq"),
            reads: READS.to_vec(),
            expected: SMEARED.to_vec(),
            stderr: "sbx-smearer: 4 reads, 4 smeared, 0 rejected, 6 ambiguous duplex bases\n",
        },
        // File in, gzipped file out.
        SuccessfulRunCase {
            options: &[],
            input: Input::File,
            output: Some("out.fastq.gz"),
            reads: READS.to_vec(),
            expected: SMEARED.to_vec(),
            stderr: "sbx-smearer: 4 reads, 4 smeared, 0 rejected, 6 ambiguous duplex bases\n",
        },
        // Stdin to stdout.
        SuccessfulRunCase {
            options: &[],
            input: Input::Stdin,
            output: None,
            reads: READS.to_vec(),
            expected: SMEARED.to_vec(),
            stderr: "sbx-smearer: 4 reads, 4 smeared, 0 rejected, 6 ambiguous duplex bases\n",
        },
        // Lenient, with rejected reads before the smeared reads: rejected
        // reads are written unchanged and the run goes on.
        SuccessfulRunCase {
            options: &["--lenient"],
            input: Input::File,
            output: Some("out.fastq"),
            reads: [&REJECTED[..], &READS[..]].concat(),
            expected: [&REJECTED[..], &SMEARED[..]].concat(),
            stderr: "sbx-smearer: 10 reads, 4 smeared, 6 rejected, 6 ambiguous duplex bases\n",
        },
        // Other output quality scores.
        SuccessfulRunCase {
            options: &["--output-quality-scores", "5I%:"],
            input: Input::File,
            output: Some("out.fastq"),
            reads: READS.to_vec(),
            expected: SMEARED_5I.to_vec(),
            stderr: "sbx-smearer: 4 reads, 4 smeared, 0 rejected, 6 ambiguous duplex bases\n",
        },
    ]
}

/// A read as its header, sequence and qualities.
type FastqRead = (&'static str, &'static str, &'static str);

/// Reads from `tests/smear.rs` that the smear accepts.
const READS: [FastqRead; 4] = [
    ("r1 YC:Z:+5LLQZ7+", "TGCACAACTACCCGTG", "HHHHH&&&&HHHHHHH"),
    ("r2\tYC:Z:2+4-2", "ACGTTGCA", "77HHHH77"),
    (
        "r3 YC:Z:+6RXI3Z5+",
        "TGCAATATACTTTGCGTG",
        "HHHHHH&&&HHH&HHHHH",
    ),
    ("r4 YC:Z:+6L1ZLQ5+", "TGCACAACTACCCGTG", "HHHHHH&H&&&HHHHH"),
];

/// [`READS`] smeared with the default output quality scores, `7H&9`. They
/// have 1, 0, 4 and 1 ambiguous duplex bases.
const SMEARED: [FastqRead; 4] = [
    ("r1 YC:Z:+5LLQZ7+", "TGCACAACTACCCGTG", "HHHHH&&&&9HHHHHH"),
    ("r2\tYC:Z:2+4-2", "ACGTTGCA", "77HHHH77"),
    (
        "r3 YC:Z:+6RXI3Z5+",
        "TGCAATATACTTTGCGTG",
        "HHHH99&&&H99&HHHHH",
    ),
    ("r4 YC:Z:+6L1ZLQ5+", "TGCACAACTACCCGTG", "HHHHH9&H&&&HHHHH"),
];

/// [`READS`] smeared with output quality scores `5I%:`.
const SMEARED_5I: [FastqRead; 4] = [
    ("r1 YC:Z:+5LLQZ7+", "TGCACAACTACCCGTG", "IIIII%%%%:IIIIII"),
    ("r2\tYC:Z:2+4-2", "ACGTTGCA", "55IIII55"),
    (
        "r3 YC:Z:+6RXI3Z5+",
        "TGCAATATACTTTGCGTG",
        "IIII::%%%I::%IIIII",
    ),
    ("r4 YC:Z:+6L1ZLQ5+", "TGCACAACTACCCGTG", "IIIII:%I%%%IIIII"),
];

/// Reads from `tests/smear.rs` that the smear rejects, one for each reject
/// reason in the order of the summary.
const REJECTED: [FastqRead; 6] = [
    // yc_missing
    ("r5", "ACG", "HHH"),
    // yc_unparsable
    ("r6 YC:Z:+3", "ACG", "HHH"),
    // yc_length_mismatch
    ("r7 YC:Z:+4+", "ACG", "HHH"),
    // yc_base_mismatch: C is neither base of R (A/G).
    ("r8 YC:Z:+1R1+", "ACA", "H&H"),
    // already_smeared
    ("r9 YC:Z:+3+", "ACG", "H9H"),
    // quality_mismatch
    ("r10 YC:Z:+3+", "ACG", "H7H"),
];

/// Returns the FASTQ text of the reads.
fn fastq(reads: &[FastqRead]) -> String {
    reads
        .iter()
        .map(|(header, seq, qual)| format!("@{header}\n{seq}\n+\n{qual}\n"))
        .collect()
}

/// What a successful run wrote.
#[derive(Debug, PartialEq, Eq)]
struct SuccessfulRun {
    /// Exit code.
    code: Option<i32>,
    /// Whether the output starts with the gzip magic bytes.
    gzipped: bool,
    /// Output reads as FASTQ text.
    fastq: String,
    /// Stderr.
    stderr: String,
}

/// Runs the program on a case's reads in a new folder and returns what it
/// wrote.
fn run_successful_case(case: &SuccessfulRunCase) -> SuccessfulRun {
    let folder = tempdir().unwrap();
    let input = fastq(&case.reads);
    let mut args = case.options.to_vec();
    if let Some(name) = case.output {
        args.extend(["-o", name]);
    }
    let stdin = match case.input {
        Input::File => {
            fs::write(folder.path().join("in.fastq"), &input).unwrap();
            args.push("in.fastq");
            ""
        }
        Input::Stdin => &input,
    };
    let output = run_program(folder.path(), &args, stdin);
    let (written, fastq) = match case.output {
        Some(name) => {
            let path = folder.path().join(name);
            (fs::read(&path).unwrap(), read_fastq(&path))
        }
        None => (
            output.stdout.clone(),
            String::from_utf8(output.stdout).unwrap(),
        ),
    };
    SuccessfulRun {
        code: output.status.code(),
        gzipped: written.starts_with(&[0x1f, 0x8b]),
        fastq,
        stderr: String::from_utf8(output.stderr).unwrap(),
    }
}

/// Runs the program in `folder` with `args` and `stdin` as its stdin.
fn run_program(folder: &Path, args: &[&str], stdin: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_sbx-smearer"))
        .current_dir(folder)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // Dropping stdin after writing closes it, so the program sees the end.
    child
        .stdin
        .take()
        .unwrap()
        .write_all(stdin.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

/// Returns the reads of a FASTQ file, plain or gzipped, as FASTQ text.
fn read_fastq(path: &Path) -> String {
    let text: Vec<u8> = Record::open(path)
        .unwrap()
        .flat_map(|record| {
            let mut text = Vec::new();
            record.unwrap().write_to(&mut text).unwrap();
            text
        })
        .collect();
    String::from_utf8(text).unwrap()
}

// Failed runs

/// Checks the exit code and stderr of each failed run, and that it leaves no
/// file in the output folder: neither `OUT` and its summary nor their temp
/// files.
#[test]
fn failed_runs_leave_no_output() {
    let cases = failed_run_cases();
    // Run the program on each input and list the output folder afterwards.
    let runs: Vec<(Option<i32>, String, Vec<String>)> = cases.iter().map(run_failed_case).collect();
    // Runs should exit 1 with the expected message and an empty output folder.
    let expected: Vec<(Option<i32>, String, Vec<String>)> = cases
        .iter()
        .map(|case| (Some(1), case.stderr.to_string(), vec![]))
        .collect();
    assert_eq!(runs, expected);
}

/// A failed run: its input and the message it should print.
struct FailedRunCase {
    /// Options, without `-o` and IN.
    options: &'static [&'static str],
    /// Text of `in.fastq`, or `None` if there is no such file.
    input: Option<String>,
    /// Output path for `-o`, in the folder `out`.
    output: &'static str,
    /// Expected stderr.
    stderr: &'static str,
}

/// Returns failed runs with the message each should print. Each input has a
/// read that is smeared before the read that fails.
fn failed_run_cases() -> Vec<FailedRunCase> {
    vec![
        // Strict, stopping on each reject reason.
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[0]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r5 rejected: no YC tag\n",
        },
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[1]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r6 rejected: YC does not parse: expected exactly two \
                     delimiters, found 1 in \"+3\"\n",
        },
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[2]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r7 rejected: YC expands to 4 bases but read has 3 bases\n",
        },
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[3]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r8 rejected: base 1 is C but its YC letter is R\n",
        },
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[4]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r9 rejected: read already has base qualities for \
                     ambiguous duplex bases (Q24 at base 1)\n",
        },
        FailedRunCase {
            options: &[],
            input: Some(fastq(&[READS[0], REJECTED[5]])),
            output: "out/out.fastq",
            stderr: "sbx-smearer: read r10 rejected: base 1 has quality 7 but its base type \
                     has quality H\n",
        },
        // A FASTQ that doesn't parse: the second read has no `@`.
        FailedRunCase {
            options: &[],
            input: Some(unparsable_fastq()),
            output: "out/out.fastq",
            stderr: "sbx-smearer: can't read in.fastq: Expected '@' but found 'r (line 5)\n",
        },
        // The same FASTQ in lenient mode.
        FailedRunCase {
            options: &["--lenient"],
            input: Some(unparsable_fastq()),
            output: "out/out.fastq",
            stderr: "sbx-smearer: can't read in.fastq: Expected '@' but found 'r (line 5)\n",
        },
        // An input file that doesn't exist.
        FailedRunCase {
            options: &[],
            input: None,
            output: "out/out.fastq",
            stderr: "sbx-smearer: can't open in.fastq: I/O error: No such file or directory \
                     (os error 2)\n",
        },
    ]
}

/// Returns a FASTQ whose second read has no `@` at the start of its header.
fn unparsable_fastq() -> String {
    let (header, seq, qual) = READS[1];
    format!("{}{header}\n{seq}\n+\n{qual}\n", fastq(&[READS[0]]))
}

/// Runs the program on a case's input in a new folder and returns the exit
/// code, stderr and the names of the files in the output folder.
fn run_failed_case(case: &FailedRunCase) -> (Option<i32>, String, Vec<String>) {
    let folder = tempdir().unwrap();
    if let Some(text) = &case.input {
        fs::write(folder.path().join("in.fastq"), text).unwrap();
    }
    fs::create_dir(folder.path().join("out")).unwrap();
    let args = [case.options, &["-o", case.output, "in.fastq"]].concat();
    let output = run_program(folder.path(), &args, "");
    (
        output.status.code(),
        String::from_utf8(output.stderr).unwrap(),
        files_in(&folder.path().join("out")),
    )
}

/// Returns the names of the files in `folder`.
fn files_in(folder: &Path) -> Vec<String> {
    read_dir(folder)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect()
}

/// Checks that a run on a gzipped input cut short exits 1 naming the input,
/// without a panic, and leaves no file in the output folder.
#[test]
fn truncated_gzip_inputs_fail_with_message() {
    let cases = truncated_gzip_cases();
    // Gzip more than one chunk of reads with the program itself and keep the
    // first half of the bytes, which ends inside a BGZF block. The second of
    // READS has no ambiguous duplex bases, so the smear leaves it unchanged
    // and strict runs don't reject it as already smeared.
    let unchanged = numbered_fastq(&many(&READS[1..2]));
    let gzipped = run_with_threads("1", "out.fastq.gz", &unchanged).bytes;
    let truncated = &gzipped[..gzipped.len() / 2];
    // Run the program on the truncated file and list the output folder
    // afterwards.
    let runs: Vec<(Option<i32>, bool, Vec<String>)> = cases
        .iter()
        .map(|options| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq.gz"), truncated).unwrap();
            fs::create_dir(folder.path().join("out")).unwrap();
            let args = [*options, &["-o", "out/out.fastq", "in.fastq.gz"]].concat();
            let output = run_program(folder.path(), &args, "");
            // Keep only the start of the message: the rest is flate2's.
            let stderr = String::from_utf8(output.stderr).unwrap();
            (
                output.status.code(),
                stderr.starts_with("sbx-smearer: can't read in.fastq.gz"),
                files_in(&folder.path().join("out")),
            )
        })
        .collect();
    // Runs should exit 1 with an empty output folder, and stderr should
    // start with the message naming the input, not with a panic.
    let expected: Vec<(Option<i32>, bool, Vec<String>)> =
        cases.iter().map(|_| (Some(1), true, vec![])).collect();
    assert_eq!(runs, expected);
}

/// Returns options for runs on a truncated gzipped input.
fn truncated_gzip_cases() -> Vec<&'static [&'static str]> {
    vec![&["-t", "4"]]
}

// Summary

/// Checks the summary JSON written next to `OUT`.
#[test]
fn summary_json_matches_expected() {
    let cases = summary_cases();
    // Run the program with -o out.fastq on each input and read the JSON.
    let summaries: Vec<Value> = cases
        .iter()
        .map(|case| {
            let folder = tempdir().unwrap();
            let input = fastq(&case.reads);
            let mut args = [case.options, &["-o", "out.fastq"]].concat();
            let stdin = match case.input {
                Input::File => {
                    fs::write(folder.path().join("in.fastq"), &input).unwrap();
                    args.push("in.fastq");
                    ""
                }
                Input::Stdin => &input,
            };
            run_program(folder.path(), &args, stdin);
            let json = fs::read_to_string(folder.path().join("out.fastq.summary.json")).unwrap();
            from_str(&json).unwrap()
        })
        .collect();
    // JSON should match the expected options and counts.
    let expected: Vec<Value> = cases.iter().map(|case| case.json.clone()).collect();
    assert_eq!(summaries, expected);
}

/// A run with `-o out.fastq`: the reads given to the program and the summary
/// it should write.
struct SummaryCase {
    /// Options, without `-o` and IN.
    options: &'static [&'static str],
    /// Where the program reads the input from.
    input: Input,
    /// Input reads.
    reads: Vec<FastqRead>,
    /// Expected summary JSON.
    json: Value,
}

/// Returns runs with `-o out.fastq` with the summary JSON each should write.
fn summary_cases() -> Vec<SummaryCase> {
    vec![
        // File in, file out, with rejected reads.
        SummaryCase {
            options: &["--lenient"],
            input: Input::File,
            reads: [&REJECTED[..], &READS[..]].concat(),
            json: json!({
                "version": env!("CARGO_PKG_VERSION"),
                "input": "in.fastq",
                "output": "out.fastq",
                "lenient": true,
                "output_quality_scores": "7H&9",
                "total_reads": 10,
                "smeared_reads": 4,
                "rejected_reads": 6,
                "rejected_by_reason": {
                    "yc_missing": 1,
                    "yc_unparsable": 1,
                    "yc_length_mismatch": 1,
                    "yc_base_mismatch": 1,
                    "already_smeared": 1,
                    "quality_mismatch": 1
                },
                "total_bases": 76,
                "ambiguous_duplex_bases": 6
            }),
        },
        // Stdin in: the summary names stdin as its input.
        SummaryCase {
            options: &[],
            input: Input::Stdin,
            reads: READS.to_vec(),
            json: json!({
                "version": env!("CARGO_PKG_VERSION"),
                "input": "stdin",
                "output": "out.fastq",
                "lenient": false,
                "output_quality_scores": "7H&9",
                "total_reads": 4,
                "smeared_reads": 4,
                "rejected_reads": 0,
                "rejected_by_reason": {
                    "yc_missing": 0,
                    "yc_unparsable": 0,
                    "yc_length_mismatch": 0,
                    "yc_base_mismatch": 0,
                    "already_smeared": 0,
                    "quality_mismatch": 0
                },
                "total_bases": 58,
                "ambiguous_duplex_bases": 6
            }),
        },
    ]
}

/// Checks that a run writing its reads to stdout leaves no file besides its
/// input: a run that pipes its reads on should leave nothing behind.
#[cfg(unix)]
#[test]
fn stdout_runs_leave_no_files() {
    let cases = stdout_run_cases();
    // Run the program on in.fastq with each option and list the folder
    // afterwards.
    let runs: Vec<(Option<i32>, Vec<String>)> = cases
        .iter()
        .map(|options| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), fastq(&READS)).unwrap();
            let args = [*options, &["in.fastq"]].concat();
            let output = run_program(folder.path(), &args, "");
            (output.status.code(), files_in(folder.path()))
        })
        .collect();
    // Runs should exit 0 with only the input in the folder.
    let expected: Vec<(Option<i32>, Vec<String>)> = cases
        .iter()
        .map(|_| (Some(0), vec!["in.fastq".to_string()]))
        .collect();
    assert_eq!(runs, expected);
}

/// Returns options that write the reads to stdout: no `-o`, and `-o` with a
/// path to stdout, which is written in place.
#[cfg(unix)]
fn stdout_run_cases() -> Vec<&'static [&'static str]> {
    vec![&[], &["-o", "/dev/stdout"]]
}

// --lenient twice

/// Checks that a lenient run on the program's own output writes the same
/// bytes again.
#[test]
fn lenient_run_on_own_output_is_unchanged() {
    let cases = lenient_twice_cases();
    // Run the program twice on each input, the second time on the output of
    // the first.
    let (first, second): (Vec<Vec<u8>>, Vec<Vec<u8>>) = cases
        .iter()
        .map(|(options, reads)| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), fastq(reads)).unwrap();
            let first_args = [*options, &["-o", "first.fastq", "in.fastq"][..]].concat();
            run_program(folder.path(), &first_args, "");
            let second_args = [*options, &["-o", "second.fastq", "first.fastq"][..]].concat();
            run_program(folder.path(), &second_args, "");
            (
                fs::read(folder.path().join("first.fastq")).unwrap(),
                fs::read(folder.path().join("second.fastq")).unwrap(),
            )
        })
        .unzip();
    // Second outputs should match the first, byte for byte.
    assert_eq!(second, first);
}

/// Returns options and reads to run twice.
fn lenient_twice_cases() -> Vec<(&'static [&'static str], Vec<FastqRead>)> {
    vec![
        // Smeared and rejected reads.
        (&["--lenient"], [&REJECTED[..], &READS[..]].concat()),
    ]
}

// Permissions

/// Checks that a new `OUT` has the same mode as a file made with
/// `File::create`, and that an existing `OUT` keeps its mode.
#[cfg(unix)]
#[test]
fn output_mode_matches_expected() {
    let cases = output_mode_cases();
    let folder = tempdir().unwrap();
    fs::write(folder.path().join("in.fastq"), fastq(&READS)).unwrap();
    // Run the program writing to each output, made beforehand with its mode
    // if it exists, and read the output's mode.
    let modes: Vec<u32> = cases
        .iter()
        .map(|(name, existing)| {
            let path = folder.path().join(name);
            if let Some(mode) = existing {
                fs::write(&path, "old text").unwrap();
                fs::set_permissions(&path, Permissions::from_mode(*mode)).unwrap();
            }
            run_program(folder.path(), &["-o", name, "in.fastq"], "");
            fs::metadata(&path).unwrap().permissions().mode() & 0o777
        })
        .collect();
    // New outputs should have the mode of a file made with File::create in
    // the same folder, existing outputs their own.
    let reference = File::create(folder.path().join("reference")).unwrap();
    let new_mode = reference.metadata().unwrap().permissions().mode() & 0o777;
    let expected: Vec<u32> = cases
        .iter()
        .map(|(_, existing)| existing.unwrap_or(new_mode))
        .collect();
    assert_eq!(modes, expected);
}

/// Returns output file names with the mode of the file already there, or
/// `None` for a new output.
#[cfg(unix)]
fn output_mode_cases() -> Vec<(&'static str, Option<u32>)> {
    vec![("new.fastq", None), ("existing.fastq", Some(0o600))]
}

// Outputs that aren't regular files

/// Checks that `-o` with a path to the program's stdout writes the reads to
/// stdout when stdout is a file.
#[cfg(unix)]
#[test]
fn stdout_path_output_writes_reads() {
    let cases = stdout_path_cases();
    // Run the program writing to each path, with its stdout redirected to a
    // file, and read that file.
    let runs: Vec<(Option<i32>, String)> = cases
        .iter()
        .map(|path| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), fastq(&READS)).unwrap();
            let stdout_path = folder.path().join("stdout.fastq");
            let status = Command::new(env!("CARGO_BIN_EXE_sbx-smearer"))
                .current_dir(folder.path())
                .args(["-o", path, "in.fastq"])
                .stdin(Stdio::null())
                .stdout(File::create(&stdout_path).unwrap())
                .stderr(Stdio::null())
                .status()
                .unwrap();
            (status.code(), fs::read_to_string(&stdout_path).unwrap())
        })
        .collect();
    // Runs should exit 0 and write the smeared reads to the file.
    let expected: Vec<(Option<i32>, String)> =
        cases.iter().map(|_| (Some(0), fastq(&SMEARED))).collect();
    assert_eq!(runs, expected);
}

/// Returns paths to the program's stdout.
#[cfg(unix)]
fn stdout_path_cases() -> Vec<&'static str> {
    vec!["/dev/stdout"]
}

/// Checks that a symlink `OUT` leaves the file it points to unchanged: a
/// failed run leaves the symlink as it was, and a successful run replaces the
/// symlink with the output.
#[cfg(unix)]
#[test]
fn symlink_output_leaves_target_unchanged() {
    let cases = symlink_output_cases();
    // Run the program writing to a symlink to a file, and read the file and
    // the path of the symlink afterwards.
    let runs: Vec<(Option<i32>, String, String)> = cases
        .iter()
        .map(|(reads, ..)| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), fastq(reads)).unwrap();
            fs::write(folder.path().join("target.fastq"), "old text").unwrap();
            symlink("target.fastq", folder.path().join("link.fastq")).unwrap();
            let output = run_program(folder.path(), &["-o", "link.fastq", "in.fastq"], "");
            (
                output.status.code(),
                fs::read_to_string(folder.path().join("target.fastq")).unwrap(),
                fs::read_to_string(folder.path().join("link.fastq")).unwrap(),
            )
        })
        .collect();
    // Runs should exit with the expected code, leave the file's text as it
    // was and have the expected text at the symlink's path.
    let expected: Vec<(Option<i32>, String, String)> = cases
        .iter()
        .map(|(_, code, text)| (Some(*code), "old text".to_string(), text.clone()))
        .collect();
    assert_eq!(runs, expected);
}

/// Returns input reads with the exit code and the text at the symlink's path
/// each run should give.
#[cfg(unix)]
fn symlink_output_cases() -> Vec<(Vec<FastqRead>, i32, String)> {
    vec![
        // Strict, stopping at a rejected read: the symlink still points to
        // the old file.
        (vec![READS[0], REJECTED[0]], 1, "old text".to_string()),
        // Successful: a regular file with the smeared reads replaces the
        // symlink.
        (READS.to_vec(), 0, fastq(&SMEARED)),
    ]
}

/// Checks that a run whose output device is full exits 1 with a message naming
/// `OUT`, plain and gzipped.
#[cfg(target_os = "linux")]
#[test]
fn full_device_output_fails_with_message() {
    let cases = full_device_cases();
    // Run the program writing to a symlink to /dev/full, which takes no
    // bytes.
    let runs: Vec<(Option<i32>, String)> = cases
        .iter()
        .map(|link| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), fastq(&READS)).unwrap();
            symlink("/dev/full", folder.path().join(link)).unwrap();
            let output = run_program(folder.path(), &["-o", link, "in.fastq"], "");
            // Keep the message up to the I/O error, whose wording is the
            // system's.
            let stderr = String::from_utf8(output.stderr).unwrap();
            let message: Vec<&str> = stderr.splitn(3, ": ").take(2).collect();
            (output.status.code(), message.join(": "))
        })
        .collect();
    // Runs should exit 1, not panic, and name the output.
    let expected: Vec<(Option<i32>, String)> = cases
        .iter()
        .map(|link| (Some(1), format!("sbx-smearer: can't write {link}")))
        .collect();
    assert_eq!(runs, expected);
}

/// Returns symlink names for `-o`, plain and gzipped.
#[cfg(target_os = "linux")]
fn full_device_cases() -> Vec<&'static str> {
    vec!["out.fastq", "out.fastq.gz"]
}

// Threads

/// Checks that `-t` takes only a whole number of at least 1.
#[test]
fn invalid_thread_counts_exit_2() {
    let cases = invalid_thread_cases();
    // Run the program with each -t value and keep the first line of stderr.
    let runs: Vec<(Option<i32>, String)> = cases
        .iter()
        .map(|(args, _)| {
            let folder = tempdir().unwrap();
            let output = run_program(folder.path(), args, "");
            let stderr = String::from_utf8(output.stderr).unwrap();
            let first_line = stderr.lines().next().unwrap_or_default().to_string();
            (output.status.code(), first_line)
        })
        .collect();
    // Runs should exit 2 with clap's message for the value.
    let expected: Vec<(Option<i32>, String)> = cases
        .iter()
        .map(|(_, value)| {
            (
                Some(2),
                format!(
                    "error: invalid value '{value}' for '--threads <N>': must be a whole \
                     number of at least 1"
                ),
            )
        })
        .collect();
    assert_eq!(runs, expected);
}

/// Returns arguments with a `-t` value below 1, and that value.
fn invalid_thread_cases() -> Vec<(&'static [&'static str], &'static str)> {
    vec![(&["-t", "0", "in.fastq"], "0")]
}

/// Checks that `-t` above 32 warns that only 32 workers are used, and that
/// the run still writes the same bytes as `-t 1`.
#[test]
fn large_thread_counts_warn() {
    let cases = large_thread_cases();
    let input = numbered_fastq(&many(&READS));
    // Run the program with -t 40 writing to each output.
    let runs: Vec<(Option<i32>, String, Vec<u8>)> = cases
        .iter()
        .map(|name| {
            let folder = tempdir().unwrap();
            fs::write(folder.path().join("in.fastq"), &input).unwrap();
            let output = run_program(folder.path(), &["-t", "40", "-o", name, "in.fastq"], "");
            (
                output.status.code(),
                String::from_utf8(output.stderr).unwrap(),
                fs::read(folder.path().join(name)).unwrap(),
            )
        })
        .collect();
    // Runs should exit 0, print the warning before the summary line, and
    // write the bytes that -t 1 writes.
    let expected: Vec<(Option<i32>, String, Vec<u8>)> = cases
        .iter()
        .map(|name| {
            (
                Some(0),
                "sbx-smearer: -t 40: only 32 workers are used\n\
                 sbx-smearer: 25000 reads, 25000 smeared, 0 rejected, 37500 ambiguous duplex \
                 bases\n"
                    .to_string(),
                run_with_threads("1", name, &input).bytes,
            )
        })
        .collect();
    assert_eq!(runs, expected);
}

/// Returns output file names.
fn large_thread_cases() -> Vec<&'static str> {
    vec!["out.fastq.gz"]
}

/// Checks that every `-t` writes the same bytes as `-t 1`, plain and gzipped;
/// that the plain output holds the smeared reads; and that the gzipped
/// output decompresses to the plain output and ends with the one BGZF
/// end-of-file block.
#[test]
fn thread_counts_write_same_bytes() {
    let cases = thread_count_cases();
    let input = numbered_fastq(&many(&READS));
    // Run the program with each -t, writing plain and gzipped output.
    let runs: Vec<(Written, Written)> = cases
        .iter()
        .map(|threads| {
            (
                run_with_threads(threads, "out.fastq", &input),
                run_with_threads(threads, "out.fastq.gz", &input),
            )
        })
        .collect();
    // Outputs should match those of -t 1, byte for byte.
    let expected: Vec<&(Written, Written)> = cases.iter().map(|_| &runs[0]).collect();
    assert_eq!(runs.iter().collect::<Vec<_>>(), expected);
    // The plain output should be the smeared reads, and the gzipped output
    // should decompress to the same bytes.
    let (plain, gzipped) = &runs[0];
    assert_eq!(plain.bytes, numbered_fastq(&many(&SMEARED)).into_bytes());
    let mut decompressed = Vec::new();
    BgzfReader::new(&gzipped.bytes[..])
        .read_to_end(&mut decompressed)
        .unwrap();
    assert_eq!(decompressed, plain.bytes);
    // The gzipped output should hold the end-of-file block once, at its end:
    // each chunk is compressed on its own, and none of them may add the block.
    let end_blocks = gzipped
        .bytes
        .windows(BGZF_EOF.len())
        .filter(|window| *window == BGZF_EOF)
        .count();
    assert_eq!((gzipped.bytes.ends_with(&BGZF_EOF), end_blocks), (true, 1));
}

/// Returns `-t` values: one worker, a few, and more than there are chunks.
fn thread_count_cases() -> Vec<&'static str> {
    vec!["1", "2", "8"]
}

/// The BGZF end-of-file block: an empty BGZF block, from section 4.1.2 of
/// the SAM specification. Readers take a file that doesn't end with it as cut
/// short.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// What a run wrote to its output file.
#[derive(Debug, PartialEq, Eq)]
struct Written {
    /// Bytes of the file, compressed if gzipped.
    bytes: Vec<u8>,
    /// Reads in the file as FASTQ text.
    fastq: String,
}

/// Runs the program with `-t threads` on `input` in a new folder and returns
/// what it wrote to output `name`.
fn run_with_threads(threads: &str, name: &str, input: &str) -> Written {
    let folder = tempdir().unwrap();
    fs::write(folder.path().join("in.fastq"), input).unwrap();
    run_program(folder.path(), &["-t", threads, "-o", name, "in.fastq"], "");
    let path = folder.path().join(name);
    Written {
        bytes: fs::read(&path).unwrap(),
        fastq: read_fastq(&path),
    }
}

/// Number of reads in the runs with `-t`: more than two chunks of 10,000.
const MANY_READS: usize = 25_000;

/// Returns [`MANY_READS`] reads by repeating `reads` in order.
fn many(reads: &[FastqRead]) -> Vec<FastqRead> {
    reads.iter().copied().cycle().take(MANY_READS).collect()
}

/// Returns the FASTQ text of the reads, renamed `r1`, `r2` and so on so that
/// each name is unique.
fn numbered_fastq(reads: &[FastqRead]) -> String {
    reads
        .iter()
        .zip(1..)
        .map(|((header, seq, qual), number)| {
            // Keep the comment fields, such as the YC tag, after the new name.
            let comment = header
                .find([' ', '\t'])
                .map_or("", |start| &header[start..]);
            format!("@r{number}{comment}\n{seq}\n+\n{qual}\n")
        })
        .collect()
}

/// Checks the exit code, output FASTQ and stderr line of each successful run
/// with `-t 4`.
#[test]
fn threaded_runs_match_expected() {
    let cases = threaded_run_cases();
    // Run the program on each input.
    let runs: Vec<SuccessfulRun> = cases.iter().map(run_threaded_case).collect();
    // Runs should exit 0 and write the expected reads and stderr line.
    let expected: Vec<SuccessfulRun> = cases
        .iter()
        .map(|case| SuccessfulRun {
            code: Some(0),
            gzipped: case.output.ends_with(".gz"),
            fastq: numbered_fastq(&case.expected),
            stderr: case.stderr.to_string(),
        })
        .collect();
    assert_eq!(runs, expected);
}

/// A successful run with `-t 4` on more reads than one chunk.
struct ThreadedRunCase {
    /// Options, without `-t`, `-o` and IN.
    options: &'static [&'static str],
    /// Output file name for `-o`.
    output: &'static str,
    /// Input reads, before numbering.
    reads: Vec<FastqRead>,
    /// Expected output reads, before numbering.
    expected: Vec<FastqRead>,
    /// Expected stderr.
    stderr: &'static str,
}

/// Returns successful runs with `-t 4` with the reads and stderr line each
/// should write.
fn threaded_run_cases() -> Vec<ThreadedRunCase> {
    vec![
        // Lenient: rejected reads are written unchanged in their places. The
        // reads have 6 ambiguous duplex bases in every 4, and each rejected
        // read replaces a read with 1.
        ThreadedRunCase {
            options: &["--lenient"],
            output: "out.fastq",
            reads: with_rejected(many(&READS)),
            expected: with_rejected(many(&SMEARED)),
            stderr: "sbx-smearer: 25000 reads, 24997 smeared, 3 rejected, 37497 ambiguous \
                     duplex bases\n",
        },
    ]
}

/// Replaces three reads with rejected reads: `r5001` in the middle of the
/// first chunk, `r7001` later in the same chunk and `r15001` in the second.
fn with_rejected(mut reads: Vec<FastqRead>) -> Vec<FastqRead> {
    reads[5_000] = REJECTED[0];
    reads[7_000] = REJECTED[1];
    reads[15_000] = REJECTED[2];
    reads
}

/// Runs the program with `-t 4` on a case's reads in a new folder and returns
/// what it wrote.
fn run_threaded_case(case: &ThreadedRunCase) -> SuccessfulRun {
    let folder = tempdir().unwrap();
    fs::write(folder.path().join("in.fastq"), numbered_fastq(&case.reads)).unwrap();
    let args = [case.options, &["-t", "4", "-o", case.output, "in.fastq"]].concat();
    let output = run_program(folder.path(), &args, "");
    let path = folder.path().join(case.output);
    SuccessfulRun {
        code: output.status.code(),
        gzipped: fs::read(&path).unwrap().starts_with(&[0x1f, 0x8b]),
        fastq: read_fastq(&path),
        stderr: String::from_utf8(output.stderr).unwrap(),
    }
}

/// Checks that a run failing in a later chunk names the first failing read in
/// input order, even when a worker reaches a later one first, and leaves no
/// file in the output folder.
#[test]
fn late_failed_runs_name_first_read() {
    let cases = late_failed_run_cases();
    // Run the program on each input and list the output folder afterwards.
    let runs: Vec<(Option<i32>, String, Vec<String>)> = cases.iter().map(run_failed_case).collect();
    // Runs should exit 1 naming the first failing read, with an empty output
    // folder.
    let expected: Vec<(Option<i32>, String, Vec<String>)> = cases
        .iter()
        .map(|case| (Some(1), case.stderr.to_string(), vec![]))
        .collect();
    assert_eq!(runs, expected);
}

/// Returns strict and lenient runs on reads that fail in the second or third
/// chunk, with the message each should print.
fn late_failed_run_cases() -> Vec<FailedRunCase> {
    let rejected = numbered_fastq(&with_late_rejected(many(&READS)));
    let both = unparsable_read(&numbered_fastq(&with_late_rejected(many(&READS))), 24_001);
    vec![
        // Strict, with rejected reads in the second and third chunks. The
        // output is gzipped so that the test also covers a failed gzipped run.
        FailedRunCase {
            options: &["-t", "4"],
            input: Some(rejected),
            output: "out/out.fastq.gz",
            stderr: "sbx-smearer: read r15001 rejected: no YC tag\n",
        },
        // Lenient, with a rejected read in the second chunk and a read that
        // doesn't parse in the third: the run writes the rejected read and
        // stops at the read that doesn't parse.
        FailedRunCase {
            options: &["--lenient", "-t", "4"],
            input: Some(both),
            output: "out/out.fastq",
            stderr: "sbx-smearer: can't read in.fastq: Expected '@' but found 'r (line 96001)\n",
        },
    ]
}

/// Replaces two reads with rejected reads: `r15001` in the second chunk and
/// `r24001` in the third.
fn with_late_rejected(mut reads: Vec<FastqRead>) -> Vec<FastqRead> {
    reads[15_000] = REJECTED[0];
    reads[24_000] = REJECTED[1];
    reads
}

/// Returns the FASTQ text with the `@` removed from the header of read
/// `number`, counted from 1, so that the read doesn't parse.
fn unparsable_read(text: &str, number: usize) -> String {
    let header_line = (number - 1) * 4;
    text.split_inclusive('\n')
        .enumerate()
        .map(|(index, line)| {
            if index == header_line {
                &line[1..]
            } else {
                line
            }
        })
        .collect()
}

// Stdin that stays open

/// Checks that a failed run exits while stdin stays open and more reads keep
/// arriving: the reader stops after its chunk instead of reading to the end.
#[cfg(unix)]
#[test]
fn failed_runs_stop_while_stdin_stays_open() {
    let cases = open_stdin_cases();
    // More reads than 32 chunks arrive before the deadline, so the run can't
    // end by running out of input.
    let block = fastq(&READS.repeat(250));
    let runs: Vec<(Option<i32>, bool)> = cases
        .iter()
        .map(|case| {
            let folder = tempdir().unwrap();
            let stdout = if case.closed_stdout {
                Stdio::piped()
            } else {
                Stdio::null()
            };
            let mut child = spawn_program(folder.path(), &[], stdout);
            // A closed stdout makes the program's first write fail.
            drop(child.stdout.take());
            // Feed stdin on its own thread, so that this thread can enforce
            // the deadline while a write waits on a full pipe. A failed
            // write means the program has exited and closed its stdin.
            let mut stdin = child.stdin.take().unwrap();
            let first = fastq(case.first);
            let block = block.clone();
            let feeder = spawn(move || {
                if stdin.write_all(first.as_bytes()).is_ok() {
                    while stdin.write_all(block.as_bytes()).is_ok() {}
                }
            });
            let status = wait_until_deadline(&mut child);
            feeder.join().unwrap();
            let mut stderr = String::new();
            child
                .stderr
                .take()
                .unwrap()
                .read_to_string(&mut stderr)
                .unwrap();
            (
                status.and_then(|status| status.code()),
                stderr.starts_with(case.stderr),
            )
        })
        .collect();
    // Runs should exit 1 before the deadline with the expected message.
    let expected: Vec<(Option<i32>, bool)> = cases.iter().map(|_| (Some(1), true)).collect();
    assert_eq!(runs, expected);
}

/// A run that fails while its stdin stays open.
#[cfg(unix)]
struct OpenStdinCase {
    /// Reads sent before the blocks of [`READS`].
    first: &'static [FastqRead],
    /// Whether the program's stdout is a pipe closed at the start.
    closed_stdout: bool,
    /// Start of the expected stderr.
    stderr: &'static str,
}

/// Returns runs that fail while stdin stays open, with the start of the
/// message each should print.
#[cfg(unix)]
fn open_stdin_cases() -> Vec<OpenStdinCase> {
    vec![
        // Strict, with a rejected first read.
        OpenStdinCase {
            first: &[REJECTED[0]],
            closed_stdout: false,
            stderr: "sbx-smearer: read r5 rejected: no YC tag\n",
        },
        // Valid reads, written to a closed stdout.
        OpenStdinCase {
            first: &[],
            closed_stdout: true,
            stderr: "sbx-smearer: can't write stdout",
        },
    ]
}

/// Starts the program in `folder` with `args`, with stdin and stderr piped.
#[cfg(unix)]
fn spawn_program(folder: &Path, args: &[&str], stdout: Stdio) -> Child {
    Command::new(env!("CARGO_BIN_EXE_sbx-smearer"))
        .current_dir(folder)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(stdout)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap()
}

/// Waits up to 10 seconds for the program to exit and returns its exit
/// status. Kills it and returns `None` if it is still running then.
#[cfg(unix)]
fn wait_until_deadline(child: &mut Child) -> Option<ExitStatus> {
    let deadline = Instant::now() + Duration::from_secs(10);
    while Instant::now() < deadline {
        if let Some(status) = child.try_wait().unwrap() {
            return Some(status);
        }
        sleep(Duration::from_millis(10));
    }
    child.kill().unwrap();
    child.wait().unwrap();
    None
}

// HG002

/// Checks the counts of a strict run on the HG002 reads. Skipped when the file
/// isn't there, as on CI.
#[test]
fn hg002_counts_match_expected() {
    let Some(path) = hg002_path() else {
        eprintln!("note: HG002_sbx.fastq.gz not found, skipping the HG002 test");
        return;
    };
    let cases = hg002_cases();
    // Run the program on the HG002 reads and read the counts from the summary.
    let runs: Vec<(Option<i32>, [u64; 4])> = cases
        .iter()
        .map(|case| {
            let folder = tempdir().unwrap();
            let output = Command::new(env!("CARGO_BIN_EXE_sbx-smearer"))
                .args(case.options)
                .arg("-o")
                .arg(folder.path().join("out.fastq"))
                .arg(&path)
                .output()
                .unwrap();
            let summary_path = folder.path().join("out.fastq.summary.json");
            let json = fs::read_to_string(&summary_path).unwrap();
            let summary: Value = from_str(&json).unwrap();
            let counts = [
                "total_reads",
                "smeared_reads",
                "rejected_reads",
                "ambiguous_duplex_bases",
            ]
            .map(|key| summary[key].as_u64().unwrap());
            (output.status.code(), counts)
        })
        .collect();
    // Runs should exit 0 with the expected counts.
    let expected: Vec<(Option<i32>, [u64; 4])> = cases
        .iter()
        .map(|case| {
            (
                Some(0),
                [
                    case.total_reads,
                    case.smeared_reads,
                    case.rejected_reads,
                    case.ambiguous_duplex_bases,
                ],
            )
        })
        .collect();
    assert_eq!(runs, expected);
}

/// Returns the path of `HG002_sbx.fastq.gz` in `SBX_SMEARER_TESTDATA`, or in
/// `./data` when the variable is unset. Returns `None` if the file isn't there.
fn hg002_path() -> Option<PathBuf> {
    let folder = env::var_os("SBX_SMEARER_TESTDATA").map_or(PathBuf::from("data"), PathBuf::from);
    let path = folder.join("HG002_sbx.fastq.gz");
    path.is_file().then_some(path)
}

/// A run on the HG002 reads with the counts it should give.
struct Hg002Case {
    /// Options, without IN.
    options: &'static [&'static str],
    total_reads: u64,
    smeared_reads: u64,
    rejected_reads: u64,
    ambiguous_duplex_bases: u64,
}

/// Returns runs on the HG002 reads with the counts each should give.
fn hg002_cases() -> Vec<Hg002Case> {
    vec![
        // Strict.
        Hg002Case {
            options: &[],
            total_reads: 10000,
            smeared_reads: 10000,
            rejected_reads: 0,
            ambiguous_duplex_bases: 23798,
        },
    ]
}
