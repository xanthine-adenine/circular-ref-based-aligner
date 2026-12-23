use anyhow::{Result, bail, ensure};
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum Strand {
    #[serde(rename = "+")]
    Forward,
    #[serde(rename = "-")]
    Reverse,
}

impl Strand {
    pub(crate) const BOTH: [Self; 2] = [Self::Forward, Self::Reverse];
}

#[derive(Debug, Clone)]
pub struct Record {
    id: String,
    sequence: Vec<u8>,
    qualities: Option<Vec<u8>>,
}

impl Record {
    pub fn new(
        id: impl Into<String>,
        sequence: impl Into<Vec<u8>>,
        qualities: Option<Vec<u8>>,
    ) -> Result<Self> {
        let id = id.into();
        let mut sequence = sequence.into();
        ensure!(!id.is_empty(), "empty sequence ID");
        ensure!(!sequence.is_empty(), "empty sequence for {id}");
        if let Some(q) = &qualities {
            ensure!(
                q.len() == sequence.len(),
                "quality length differs from sequence length for {id}"
            );
        }
        for (i, base) in sequence.iter_mut().enumerate() {
            *base = match base.to_ascii_uppercase() {
                b'U' => b'T',
                b @ (b'A' | b'C' | b'G' | b'T' | b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B'
                | b'D' | b'H' | b'V' | b'N') => b,
                _ => bail!("invalid base for {id} at offset {i}"),
            };
        }
        Ok(Self {
            id,
            sequence,
            qualities,
        })
    }

    pub fn id(&self) -> &str {
        &self.id
    }

    pub fn bases(&self) -> &[u8] {
        &self.sequence
    }

    pub fn qualities(&self) -> Option<&[u8]> {
        self.qualities.as_deref()
    }

    pub fn oriented(&self, strand: Strand) -> Oriented<'_> {
        Oriented { read: self, strand }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Oriented<'a> {
    pub read: &'a Record,
    pub strand: Strand,
}

impl Oriented<'_> {
    fn index(self, offset: usize) -> usize {
        match self.strand {
            Strand::Forward => offset,
            Strand::Reverse => self.read.sequence.len() - 1 - offset,
        }
    }

    pub fn base(self, offset: usize) -> u8 {
        let base = self.read.sequence[self.index(offset)];
        if self.strand == Strand::Forward {
            return base;
        }
        match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'R' => b'Y',
            b'Y' => b'R',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            _ => base,
        }
    }

    pub fn quality(self, offset: usize) -> Option<u8> {
        self.read.qualities().map(|q| q[self.index(offset)])
    }
}

pub(crate) fn wrap_sub(position: usize, offset: usize, len: usize) -> usize {
    (position + len - offset % len) % len
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_and_orient() {
        let read = Record::new("a", "acguRYSWKMBDHVn", Some((0..15).collect())).unwrap();
        assert_eq!(read.bases(), b"ACGTRYSWKMBDHVN");
        let reverse = read.oriented(Strand::Reverse);
        assert_eq!(
            (0..15).map(|i| reverse.base(i)).collect::<Vec<_>>(),
            b"NBDHVKMWSRYACGT"
        );
        assert_eq!(reverse.quality(0), Some(14));
        assert_eq!(reverse.quality(13), Some(1));
        assert_eq!(wrap_sub(10, 2040, 1000), 970);
    }

    #[test]
    fn reject_invalid_records() {
        assert!(Record::new("x", "", None).is_err());
        assert!(Record::new("x", "AA-X", None).is_err());
        assert!(Record::new("x", "AC", Some(vec![7])).is_err());
    }
}
