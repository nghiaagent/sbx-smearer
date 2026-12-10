//! The smear against real Demux 1.2.0 output for the same reads. Needs local
//! data: SBX_SMEARER_TESTDATA holding `<name>.fastq.gz` and the Demux run on
//! it under `oracle/<name>/demux-1.2.0/` (see README.md). Without it the test
//! prints a note and passes.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use sbx_smearer::array::Alignment;
use sbx_smearer::fastq::{self, Reader, Record};
use sbx_smearer::smear::{smear, Tiers};
use sbx_smearer::yc::Yc;
use sbx_smearer_oracle::compare::{classify, key, Tally};

/// Demux 1.2.0 output FASTQ under one run directory.
fn demux_output(dir: &Path) -> Option<PathBuf> {
    std::fs::read_dir(dir)
        .ok()?
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().starts_with("HPSID_"))
        .flat_map(|e| std::fs::read_dir(e.path()).into_iter().flatten())
        .filter_map(Result::ok)
        .map(|e| e.path())
        .find(|p| p.extension().is_some_and(|x| x == "fastq"))
}

/// (name, input FASTQ, Demux 1.2.0 FASTQ) for every slice with a run.
fn slices() -> Vec<(String, PathBuf, PathBuf)> {
    let Some(data) = std::env::var_os("SBX_SMEARER_TESTDATA").map(PathBuf::from) else {
        return Vec::new();
    };
    let Ok(runs) = std::fs::read_dir(data.join("oracle")) else {
        return Vec::new();
    };
    let mut out: Vec<_> = runs
        .filter_map(Result::ok)
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            let input = data.join(format!("{name}.fastq.gz"));
            let demux = demux_output(&e.path().join("demux-1.2.0"))?;
            input.exists().then_some((name, input, demux))
        })
        .collect();
    out.sort();
    out
}

fn load(path: &Path) -> Vec<Record> {
    Reader::new(fastq::open(path).unwrap())
        .collect::<std::io::Result<_>>()
        .unwrap()
}

/// Measured 0.9990 to 0.9992 on 2026-12-10.
const LOW_AGREE_MIN: f64 = 0.998;

// 1.2 also moves `&` and YC, and its aligner can change the sequence, so the
// check is on which bases fall below Q30, over reads whose sequence 1.2 left
// unchanged.
#[test]
fn smear_agrees_with_demux_1_2_below_q30() {
    let tiers = Tiers::default();
    let slices = slices();
    if slices.is_empty() {
        eprintln!("skipped: no Demux runs under SBX_SMEARER_TESTDATA/oracle");
        return;
    }
    for (name, input, demux) in slices {
        let want: HashMap<String, Record> = load(&demux)
            .into_iter()
            .map(|r| (key(r.name()).to_string(), r))
            .collect();
        let mut tally = Tally::default();
        for mut r in load(&input) {
            let yc = Yc::parse(r.yc().unwrap()).unwrap();
            let aln = Alignment::from_read(&r.seq, &yc).unwrap();
            r.qual = smear(&r.seq, &aln, tiers).qual;
            let Some(b) = want.get(key(r.name())) else {
                continue;
            };
            tally.add(classify(&r, b, tiers.concordant, tiers.ambiguous));
            if r.seq == b.seq {
                tally.bases.add(&r.qual, &b.qual, b'?');
            }
        }
        let b = tally.bases;
        let low = (b.low_both + b.low_only_a + b.low_only_b) as f64;
        let low_agree = b.low_both as f64 / low;
        eprintln!(
            "{name}: below-Q30 agreement {low_agree:.5} (both {}, smear only {}, 1.2 only {})",
            b.low_both, b.low_only_a, b.low_only_b
        );
        assert!(
            low_agree > LOW_AGREE_MIN,
            "{name}: below-Q30 agreement {low_agree:.5}"
        );
    }
}
