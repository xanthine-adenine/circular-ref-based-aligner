use std::cmp::Reverse;
use std::collections::BTreeMap;

use crate::index::{Index, Occurrence, seeds};
use crate::sequence::wrap_sub;
use crate::{Record, Strand, WorkLimit};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Candidate {
    pub reference: usize,
    pub strand: Strand,
    pub start: usize,
    support: usize,
}

#[derive(Default)]
struct Event {
    voted: bool,
    change: isize,
}

type Events = BTreeMap<(usize, Strand, usize), Event>;

#[derive(Default)]
pub(crate) struct Votes {
    pub candidates: Vec<Candidate>,
    pub seedable: bool,
    pub excluded: usize,
    pub occurrences: usize,
}

impl Votes {
    pub fn collect(
        &mut self,
        read: &Record,
        references: &[Record],
        index: &Index,
        max_frequency: Option<usize>,
        max_occurrences: usize,
        radius: usize,
    ) -> Result<(), WorkLimit> {
        self.candidates.clear();
        self.excluded = 0;
        self.occurrences = 0;
        self.seedable = false;
        let mut events = Events::new();
        for strand in Strand::BOTH {
            let query = read.oriented(strand);
            let bases = (0..read.bases().len()).map(|i| query.base(i));
            for (offset, key) in seeds(bases, index.k) {
                self.seedable = true;
                let hits = index.lookup(key);
                if max_frequency.is_some_and(|limit| hits.len() > limit) {
                    self.excluded += 1;
                    continue;
                }
                if hits.len() > max_occurrences - self.occurrences {
                    return Err(WorkLimit::Occurrences);
                }
                self.occurrences += hits.len();
                for group in hits.chunk_by(|a, b| a.reference == b.reference) {
                    let len = references[group[0].reference].bases().len();
                    add_offset(&mut events, group, strand, offset, len, radius);
                }
            }
        }
        candidates(events, &mut self.candidates);
        Ok(())
    }

    pub fn rank(&mut self, keep: usize) -> usize {
        self.candidates.sort_unstable_by_key(|c| Reverse(c.support));
        if self.candidates.len() <= keep {
            return self.candidates.len();
        }
        let cutoff = self.candidates[keep - 1].support;
        self.candidates.partition_point(|c| c.support >= cutoff)
    }
}

fn add_offset(
    events: &mut Events,
    hits: &[Occurrence],
    strand: Strand,
    offset: usize,
    len: usize,
    radius: usize,
) {
    let reference = hits[0].reference;
    let key = |pos| (reference, strand, pos);
    let radius = radius.min(len / 2);
    let mut initial = 1;
    // One vote per offset everywhere except the uncovered gaps between consecutive hits.
    let mut previous = hits.last().unwrap().position;
    for hit in hits {
        let start = wrap_sub(hit.position, offset, len);
        events.entry(key(start)).or_default().voted = true;
        let distance = if previous < hit.position {
            hit.position - previous
        } else {
            len - previous + hit.position
        };
        if distance > 2 * radius + 1 {
            let from = (wrap_sub(previous, offset, len) + radius + 1) % len;
            let to = wrap_sub(start, radius, len);
            events.entry(key(from)).or_default().change -= 1;
            events.entry(key(to)).or_default().change += 1;
            if from > to {
                initial = 0;
            }
        }
        previous = hit.position;
    }
    if initial != 0 {
        events.entry(key(0)).or_default().change += initial;
    }
}

fn candidates(events: Events, output: &mut Vec<Candidate>) {
    let mut previous = None;
    let mut support = 0;
    for ((reference, strand, start), event) in events {
        if previous != Some((reference, strand)) {
            previous = Some((reference, strand));
            support = 0;
        }
        support += event.change;
        if event.voted {
            debug_assert!(support > 0);
            output.push(Candidate {
                reference,
                strand,
                start,
                support: support as usize,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_offsets_count_once_in_wrapped_windows() {
        for len in 1..=9 {
            for mask in 1..1 << len {
                let hits = (0..len)
                    .filter(|p| mask & (1 << p) != 0)
                    .map(|position| Occurrence {
                        reference: 0,
                        position,
                    })
                    .collect::<Vec<_>>();
                for radius in 0..=len / 2 + 1 {
                    let mut events = Events::new();
                    let offsets = [0, 2, len + 1];
                    for offset in offsets {
                        add_offset(&mut events, &hits, Strand::Forward, offset, len, radius);
                    }
                    let mut actual = Vec::new();
                    candidates(events, &mut actual);
                    let expected = (0..len)
                        .filter_map(|start| {
                            let distances = offsets.map(|offset| {
                                hits.iter()
                                    .map(|hit| {
                                        let d = start.abs_diff(wrap_sub(hit.position, offset, len));
                                        d.min(len - d)
                                    })
                                    .min()
                                    .unwrap()
                            });
                            distances.contains(&0).then(|| Candidate {
                                reference: 0,
                                strand: Strand::Forward,
                                start,
                                support: distances.iter().filter(|&&d| d <= radius).count(),
                            })
                        })
                        .collect::<Vec<_>>();
                    assert_eq!(actual, expected, "len={len}, mask={mask}, radius={radius}");
                }
            }
        }
    }
}
