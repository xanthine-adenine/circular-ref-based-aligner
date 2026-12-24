use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, ErrorKind, Read, Write};
use std::ops::Range;
use std::path::Path;

use anyhow::{Context, Result, ensure};
use sha2::{Digest, Sha256};

use crate::Record;

const MAGIC: &[u8; 8] = b"CRALIGN\0";
const VERSION: u8 = 1;
const ENCODING: &[u8; 4] = b"ACGT";

pub(crate) fn digest(references: &[Record]) -> [u8; 32] {
    let mut hash = Sha256::new();
    for reference in references {
        for bytes in [reference.id().as_bytes(), reference.bases()] {
            hash.update((bytes.len() as u64).to_le_bytes());
            hash.update(bytes);
        }
    }
    hash.finalize().into()
}

pub(crate) fn seeds(
    bases: impl Iterator<Item = u8>,
    k: usize,
) -> impl Iterator<Item = (usize, u64)> {
    let mask = u64::MAX >> (64 - 2 * k);
    let (mut packed, mut valid) = (0, 0);
    bases.enumerate().filter_map(move |(i, base)| {
        let bits = match base {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                valid = 0;
                return None;
            }
        };
        packed = ((packed << 2) | bits) & mask;
        valid += 1;
        (valid >= k).then(|| (i + 1 - k, packed))
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Occurrence {
    pub reference: usize,
    pub position: usize,
}

pub(crate) struct Index {
    pub k: usize,
    ranges: HashMap<u64, Range<usize>>,
    entries: Vec<Occurrence>,
}

impl Index {
    fn build(references: &[Record], k: usize) -> Self {
        let occurrences = || {
            references
                .iter()
                .enumerate()
                .flat_map(|(reference, record)| {
                    let bases = record
                        .bases()
                        .iter()
                        .copied()
                        .cycle()
                        .take(record.bases().len() + k - 1);
                    seeds(bases, k).map(move |(position, key)| {
                        (
                            key,
                            Occurrence {
                                reference,
                                position,
                            },
                        )
                    })
                })
        };
        let mut ranges = HashMap::new();
        for (key, _) in occurrences() {
            ranges.entry(key).or_insert(0..0).end += 1;
        }
        let mut total = 0;
        for range in ranges.values_mut() {
            let count = range.end;
            *range = total..total;
            total += count;
        }
        let mut entries = vec![
            Occurrence {
                reference: 0,
                position: 0
            };
            total
        ];
        for (key, occurrence) in occurrences() {
            let range = ranges.get_mut(&key).unwrap();
            entries[range.end] = occurrence;
            range.end += 1;
        }
        Self { k, ranges, entries }
    }

    fn header(k: usize, digest: &[u8; 32]) -> Vec<u8> {
        [&[VERSION, k as u8][..], ENCODING, digest].concat()
    }

    pub fn digest(&self, references: &[u8; 32]) -> String {
        format!("{:x}", Sha256::digest(Self::header(self.k, references)))
    }

    pub fn lookup(&self, key: u64) -> &[Occurrence] {
        self.ranges
            .get(&key)
            .map_or(&[], |range| &self.entries[range.clone()])
    }

    pub fn open(
        references: &[Record],
        k: usize,
        digest: &[u8; 32],
        cache: Option<&Path>,
    ) -> Result<Self> {
        ensure!((1..=32).contains(&k), "seed length must be in 1..=32");
        let Some(path) = cache else {
            return Ok(Self::build(references, k));
        };
        let header = Self::header(k, digest);
        let mut existing = match File::open(path) {
            Ok(file) => Some(BufReader::new(file)),
            Err(err) if err.kind() == ErrorKind::NotFound => None,
            Err(err) => return Err(err.into()),
        };
        if let Some(reader) = &mut existing {
            let mut magic = [0; 8];
            reader
                .read_exact(&mut magic)
                .context("missing index header")?;
            ensure!(&magic == MAGIC, "refusing to overwrite a non-index file");
            if let Ok(index) = Self::load(reader, &header, references, k) {
                return Ok(index);
            }
        }
        let index = Self::build(references, k);
        let file = if existing.is_some() {
            File::create(path)?
        } else {
            File::create_new(path)?
        };
        let mut writer = BufWriter::new(file);
        writer.write_all(MAGIC)?;
        writer.write_all(&header)?;
        let mut hash = Sha256::new();
        let mut keys: Vec<_> = index.ranges.keys().copied().collect();
        keys.sort_unstable();
        for key in keys {
            for hit in index.lookup(key) {
                for value in [key, hit.reference as u64, hit.position as u64] {
                    hash.update(value.to_le_bytes());
                    writer.write_all(&value.to_le_bytes())?;
                }
            }
        }
        writer.write_all(&hash.finalize())?;
        writer.flush()?;
        Ok(index)
    }

    fn load(
        reader: &mut BufReader<File>,
        header: &[u8],
        references: &[Record],
        k: usize,
    ) -> Result<Self> {
        let mut stored = vec![0; header.len()];
        reader.read_exact(&mut stored)?;
        ensure!(stored == header, "stale index");
        let size = usize::try_from(reader.get_ref().metadata()?.len())?;
        let bytes = size
            .checked_sub(MAGIC.len() + header.len() + 32)
            .context("truncated index")?;
        let total: usize = references.iter().map(|r| r.bases().len()).sum();
        ensure!(
            bytes % 24 == 0 && bytes / 24 <= total,
            "invalid index length"
        );
        let mut entries = Vec::with_capacity(bytes / 24);
        let mut ranges = HashMap::<u64, Range<usize>>::new();
        let mut hash = Sha256::new();
        let mut number = || -> Result<u64> {
            let mut buf = [0; 8];
            reader.read_exact(&mut buf)?;
            hash.update(buf);
            Ok(u64::from_le_bytes(buf))
        };
        for i in 0..bytes / 24 {
            let key = number()?;
            let reference = usize::try_from(number()?)?;
            let position = usize::try_from(number()?)?;
            ensure!(
                references
                    .get(reference)
                    .is_some_and(|r| position < r.bases().len()),
                "invalid occurrence"
            );
            let range = ranges.entry(key).or_insert(i..i);
            ensure!(range.end == i, "noncontiguous seed occurrences");
            let hit = Occurrence {
                reference,
                position,
            };
            ensure!(
                range.start == i || entries[i - 1] < hit,
                "unordered seed occurrences"
            );
            entries.push(hit);
            range.end += 1;
        }
        let mut checksum = [0; 32];
        reader.read_exact(&mut checksum)?;
        ensure!(
            checksum[..] == hash.finalize()[..],
            "invalid index checksum"
        );
        Ok(Self { k, ranges, entries })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_circular_start_once_even_on_short_references() {
        let references = ["acgu", "AA", "NTA"].map(|s| Record::new(s, s, None).unwrap());
        let index = Index::build(&references, 3);
        assert_eq!(index.entries.len(), 6);
        assert_eq!(index.lookup(0).len(), 2);
        let (_, key) = seeds(b"TAC".iter().copied(), 3).next().unwrap();
        assert_eq!(
            index.lookup(key),
            &[Occurrence {
                reference: 0,
                position: 3
            }]
        );
        assert_eq!(
            seeds(b"NATTNGG".iter().copied(), 2).collect::<Vec<_>>(),
            [(1, 3), (2, 15), (5, 10)]
        );
        assert_eq!(
            seeds([b'T'; 32].into_iter(), 32).next(),
            Some((0, u64::MAX))
        );
    }
}
