//! Turn consensus reads with YC into synthetic raw SBX-D reads for real
//! Demux runs, plus a matching sample sheet.
//!
//! cargo run --release --bin synth_raw -- BUNDLE IN.fastq[.gz] OUT_PREFIX [--trailer]
//!
//! Writes OUT_PREFIX.fastq (raw reads, original names, constant quality) and
//! OUT_PREFIX.sample_sheet.csv. Reads whose YC doesn't fit are skipped and
//! counted on stderr.

use std::collections::BTreeSet;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use sbx_smearer::array::Alignment;
use sbx_smearer::fastq::{self, Reader};
use sbx_smearer::yc::Yc;
use sbx_smearer_oracle::bundle::{sid_number, Sids};
use sbx_smearer_oracle::synth::{raw_read, Options};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    if pos.len() != 3 {
        eprintln!("usage: synth_raw BUNDLE IN.fastq[.gz] OUT_PREFIX [--trailer]");
        std::process::exit(2);
    }
    let opts = Options {
        trailer: args.iter().any(|a| a == "--trailer"),
    };
    let sids = Sids::from_bundle(&PathBuf::from(pos[0]))?;
    let prefix = pos[2];
    let mut out = BufWriter::new(std::fs::File::create(format!("{prefix}.fastq"))?);
    let mut used = BTreeSet::new();
    let (mut written, mut skipped) = (0usize, 0usize);
    for rec in Reader::new(fastq::open(&PathBuf::from(pos[1]))?) {
        let rec = rec?;
        let parsed = rec
            .yc()
            .ok_or("no YC")
            .and_then(|t| Yc::parse(t).map_err(|_| "bad YC"))
            .and_then(|yc| Alignment::from_read(&rec.seq, &yc).map_err(|_| "YC doesn't fit"));
        let (Ok(aln), Some(n)) = (parsed, sid_number(rec.name())) else {
            skipped += 1;
            continue;
        };
        let sid = sids
            .get(n)
            .ok_or_else(|| format!("no HPSID_{n:03} in bundle"))?;
        used.insert(n);
        let raw = raw_read(&rec.seq, &aln, sid, opts);
        writeln!(out, "@{}", rec.name())?;
        out.write_all(&raw)?;
        writeln!(out, "\n+")?;
        out.write_all(&vec![b'I'; raw.len()])?;
        writeln!(out)?;
        written += 1;
    }
    let mut sheet = std::fs::File::create(format!("{prefix}.sample_sheet.csv"))?;
    writeln!(sheet, "sample_name,sample_sid")?;
    for n in used {
        writeln!(
            sheet,
            "HPSID_{n:03},{}",
            String::from_utf8_lossy(sids.get(n).unwrap())
        )?;
    }
    eprintln!("wrote {written} raw reads, skipped {skipped}");
    Ok(())
}
