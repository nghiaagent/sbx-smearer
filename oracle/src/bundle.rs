//! Sample index (SID) sequences read at run time from an XOOS Demux adapter
//! bundle. Nothing from the bundle is stored in this repository; point
//! `--adapter-bundle` at the zip from a Demux container
//! (`/resources/adapter-design-bundle.zip`) or at an unpacked copy.

use std::collections::HashMap;
use std::fs;
use std::io::{self, Read};
use std::path::Path;

/// SBX-D SIDs by number: HPSID_005 is key 5.
#[derive(Debug, Clone, Default)]
pub struct Sids(HashMap<u32, Vec<u8>>);

/// Paths of the SBX-D SID FASTA inside the 1.2 and 1.1 bundles.
const SID_FILES: [&str; 2] = ["sids/hpsid.fa", "duplex/sid-5p.fa"];

impl Sids {
    /// Load from a bundle zip or an unpacked bundle folder.
    pub fn from_bundle(path: &Path) -> io::Result<Sids> {
        let text = if path.is_dir() {
            SID_FILES
                .iter()
                .map(|f| path.join(f))
                .find(|p| p.exists())
                .map(fs::read_to_string)
                .ok_or_else(|| not_found(path))??
        } else {
            let mut zip = zip::ZipArchive::new(fs::File::open(path)?)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            let name = SID_FILES
                .iter()
                .find(|f| zip.index_for_name(f).is_some())
                .ok_or_else(|| not_found(path))?;
            let mut text = String::new();
            zip.by_name(name)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?
                .read_to_string(&mut text)?;
            text
        };
        Sids::from_fasta(&text)
    }

    /// Parse `>HPSID_NNN_L1` records.
    pub fn from_fasta(text: &str) -> io::Result<Sids> {
        let mut map = HashMap::new();
        let mut current: Option<u32> = None;
        for line in text.lines().map(str::trim).filter(|l| !l.is_empty()) {
            if let Some(name) = line.strip_prefix('>') {
                current = name
                    .strip_prefix("HPSID_")
                    .and_then(|r| r.split('_').next())
                    .and_then(|n| n.parse().ok());
            } else if let Some(n) = current {
                map.entry(n)
                    .or_insert_with(Vec::new)
                    .extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        if map.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no HPSID records in the SID FASTA",
            ));
        }
        Ok(Sids(map))
    }

    pub fn get(&self, n: u32) -> Option<&[u8]> {
        self.0.get(&n).map(Vec::as_slice)
    }
}

fn not_found(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::NotFound,
        format!("{} has none of {}", path.display(), SID_FILES.join(", ")),
    )
}

/// The SID number from an SBX read name, which ends in `|N`
/// (`...:15|5` is HPSID_005).
pub fn sid_number(read_name: &str) -> Option<u32> {
    read_name.rsplit_once('|')?.1.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_sid_fasta_and_names() {
        let s =
            Sids::from_fasta(">HPSID_004_L1\nACGTACGTACGT\n>HPSID_005_L1\ntgcatgcatgca\n").unwrap();
        assert_eq!(s.get(4), Some(&b"ACGTACGTACGT"[..]));
        assert_eq!(s.get(5), Some(&b"TGCATGCATGCA"[..]));
        assert_eq!(s.get(6), None);
        assert_eq!(sid_number("run1:lane2:tile3:4:5:abc:15|5"), Some(5));
        assert_eq!(
            sid_number("20260521:SEQ0512:Q1:R1:1145:002Azc:15|87"),
            Some(87)
        );
        assert_eq!(sid_number("no-sid"), None);
    }
}
