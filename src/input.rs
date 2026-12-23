use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};

use anyhow::{Context, Result, ensure};
use circular_ref_based_aligner::Record;
use serde::Serialize;

struct Reader<R> {
    input: R,
    header: String,
    format: Option<u8>,
}

struct Entry {
    record: Record,
    mate: Option<u8>,
}

impl<R: BufRead> Reader<R> {
    fn new(input: R) -> Self {
        Self {
            input,
            header: String::new(),
            format: None,
        }
    }

    fn next(&mut self) -> Result<Option<Entry>> {
        while self.header.trim().is_empty() {
            self.header.clear();
            if self.input.read_line(&mut self.header)? == 0 {
                return Ok(None);
            }
        }
        let header = std::mem::take(&mut self.header);
        let marker = header.as_bytes()[0];
        ensure!(
            matches!(marker, b'>' | b'@') && *self.format.get_or_insert(marker) == marker,
            "expected FASTA or FASTQ header"
        );
        let mut fields = header[1..].split_whitespace();
        let id = fields.next().context("empty record ID")?;
        let mate = fields
            .next()
            .and_then(|field| match field.split_once(':')?.0 {
                "1" => Some(1),
                "2" => Some(2),
                _ => None,
            });
        let mut bases = Vec::new();
        let mut line = String::new();
        loop {
            line.clear();
            if self.input.read_line(&mut line)? == 0 {
                ensure!(marker == b'>', "missing FASTQ separator for {id}");
                break;
            }
            if marker == b'>' && line.starts_with('>') {
                self.header = line;
                break;
            }
            if marker == b'@' && line.starts_with('+') {
                break;
            }
            bases.extend_from_slice(line.trim_end_matches(['\r', '\n']).as_bytes());
        }
        let qualities = if marker == b'@' {
            let mut values = Vec::with_capacity(bases.len());
            while values.len() < bases.len() {
                let mut line = String::new();
                ensure!(
                    self.input.read_line(&mut line)? != 0,
                    "truncated qualities for {id}"
                );
                for value in line.trim_end_matches(['\r', '\n']).bytes() {
                    ensure!(
                        (33..=126).contains(&value),
                        "invalid FASTQ quality for {id}"
                    );
                    values.push(value - 33);
                }
            }
            Some(values)
        } else {
            None
        };
        Ok(Some(Entry {
            record: Record::new(id, bases, qualities)?,
            mate,
        }))
    }
}

type Stream = Reader<BufReader<Box<dyn Read>>>;

fn open(path: &str) -> Result<Stream> {
    let source: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path).with_context(|| format!("opening {path}"))?)
    };
    Ok(Reader::new(BufReader::new(source)))
}

pub fn references(path: &str) -> Result<Vec<Record>> {
    let mut reader = open(path)?;
    let mut records = Vec::new();
    while let Some(entry) = reader
        .next()
        .with_context(|| format!("reference record {}", records.len() + 1))?
    {
        records.push(entry.record);
    }
    Ok(records)
}

#[derive(Debug, Serialize)]
pub struct Dataset {
    pub id: String,
    pub first: String,
    pub second: Option<String>,
    pub interleaved: bool,
}

impl Dataset {
    pub fn open(&self) -> Result<Streams> {
        Ok(Streams {
            first: open(&self.first)?,
            second: self.second.as_deref().map(open).transpose()?,
            interleaved: self.interleaved,
        })
    }
}

pub struct Streams {
    first: Stream,
    second: Option<Stream>,
    interleaved: bool,
}

pub struct Item {
    pub ordinal: usize,
    pub first: Record,
    pub second: Option<Record>,
    pub pair_id: Option<String>,
}

fn pair_name(entry: &Entry, expected: u8) -> Result<&str> {
    let id = entry.record.id();
    let (name, suffix) = if let Some(s) = id.strip_suffix("/1") {
        (s, Some(1))
    } else if let Some(s) = id.strip_suffix("/2") {
        (s, Some(2))
    } else {
        (id, None)
    };
    ensure!(
        !name.is_empty()
            && suffix.is_none_or(|n| n == expected)
            && entry.mate.is_none_or(|n| n == expected),
        "expected mate {expected}, got {id}"
    );
    Ok(name)
}

impl Streams {
    pub fn next(&mut self, ordinal: usize) -> Result<Option<Item>> {
        let Some(first) = self.first.next()? else {
            if let Some(second) = &mut self.second {
                ensure!(second.next()?.is_none(), "first mate stream ended early");
            }
            return Ok(None);
        };
        let second = if let Some(second) = &mut self.second {
            Some(second.next()?.context("second mate stream ended early")?)
        } else if self.interleaved {
            Some(self.first.next()?.context("missing interleaved mate")?)
        } else {
            None
        };
        let pair_id = if let Some(second) = &second {
            let a = pair_name(&first, 1)?;
            let b = pair_name(second, 2)?;
            ensure!(a == b, "mate IDs differ ({a} and {b})");
            Some(a.to_owned())
        } else {
            None
        };
        Ok(Some(Item {
            ordinal,
            first: first.record,
            second: second.map(|s| s.record),
            pair_id,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multiline_records_and_phred33() {
        let mut reader = Reader::new(&b"@x/1 1:N:0:X\r\nAC\r\ngU\r\n+\r\n!I\r\n@+\r\n"[..]);
        let first = reader.next().unwrap().unwrap();
        assert_eq!(pair_name(&first, 1).unwrap(), "x");
        assert!(pair_name(&first, 2).is_err());
        assert_eq!(first.record.bases(), b"ACGT");
        assert_eq!(first.record.qualities().unwrap(), [0, 40, 31, 10]);
        assert!(reader.next().unwrap().is_none());

        let mut reader = Reader::new(&b">a comment\nAU\nCN\n>b\nTG"[..]);
        assert_eq!(reader.next().unwrap().unwrap().record.bases(), b"ATCN");
        assert_eq!(reader.next().unwrap().unwrap().record.id(), "b");
    }

    #[test]
    fn rejects_empty_truncated_and_overlong_records() {
        for input in [
            ">a\n>b\nA",
            "@a\nAA\n+\n!",
            "@a\nA\n+\n!!",
            "@x\nA\n",
            ">\nG",
        ] {
            assert!(Reader::new(input.as_bytes()).next().is_err());
        }
    }
}
