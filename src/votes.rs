use std::cmp::Reverse;

use crate::index::{Index, seeds};
use crate::sequence::wrap_sub;
use crate::{Record, Strand};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Vote {
    reference: usize,
    strand: Strand,
    start: usize,
    offset: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Candidate {
    pub reference: usize,
    pub strand: Strand,
    pub start: usize,
    support: usize,
}

#[derive(Default)]
pub(crate) struct Votes {
    votes: Vec<Vote>,
    counts: Vec<usize>,
    pub candidates: Vec<Candidate>,
    pub seedable: bool,
    pub excluded: usize,
}

impl Votes {
    pub fn collect(
        &mut self,
        read: &Record,
        references: &[Record],
        index: &Index,
        max_frequency: Option<usize>,
    ) {
        self.votes.clear();
        self.candidates.clear();
        self.counts.resize(read.bases().len(), 0);
        self.excluded = 0;
        self.seedable = false;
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
                for hit in hits {
                    let len = references[hit.reference].bases().len();
                    self.votes.push(Vote {
                        reference: hit.reference,
                        strand,
                        start: wrap_sub(hit.position, offset, len),
                        offset,
                    });
                }
            }
        }
    }

    pub fn hit_count(&self) -> usize {
        self.votes.len()
    }

    pub fn rank(&mut self, references: &[Record], radius: usize, keep: usize) -> usize {
        self.votes.sort_unstable();
        for votes in self
            .votes
            .chunk_by(|a, b| (a.reference, a.strand) == (b.reference, b.strand))
        {
            let len = references[votes[0].reference].bases().len();
            support(votes, len, radius, &mut self.counts, &mut self.candidates);
        }
        self.candidates.sort_unstable_by_key(|c| Reverse(c.support));
        let total = self.candidates.len();
        if total > keep {
            let cutoff = self.candidates[keep - 1].support;
            self.candidates.retain(|c| c.support >= cutoff);
        }
        total - self.candidates.len()
    }
}

fn support(
    votes: &[Vote],
    len: usize,
    radius: usize,
    counts: &mut [usize],
    candidates: &mut Vec<Candidate>,
) {
    let n = votes.len();
    let radius = radius.min(len / 2) as i128;
    // Scan the middle copy of the circle, with virtual neighbors on both sides.
    let position = |i: usize| votes[i % n].start as i128 + (i / n) as i128 * len as i128;
    let (mut left, mut right, mut distinct) = (0, 0, 0);
    for group in votes.chunk_by(|a, b| a.start == b.start) {
        let vote = group[0];
        let center = vote.start as i128 + len as i128;
        while right < 3 * n && position(right) <= center + radius {
            let count = &mut counts[votes[right % n].offset];
            distinct += usize::from(*count == 0);
            *count += 1;
            right += 1;
        }
        while left < right && position(left) < center - radius {
            let count = &mut counts[votes[left % n].offset];
            *count -= 1;
            distinct -= usize::from(*count == 0);
            left += 1;
        }
        candidates.push(Candidate {
            reference: vote.reference,
            strand: vote.strand,
            start: vote.start,
            support: distinct,
        });
    }
    for i in left..right {
        counts[votes[i % n].offset] = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_offsets_count_once_in_wrapped_windows() {
        let mut counts = [0; 4];
        for len in 1..=10 {
            let votes = (0..len)
                .flat_map(|start| {
                    (0..4)
                        .filter(move |offset| (start + offset) % 3 != 0)
                        .map(move |offset| Vote {
                            reference: 0,
                            strand: Strand::Forward,
                            start,
                            offset,
                        })
                })
                .collect::<Vec<_>>();
            for radius in 0..=len + 1 {
                let mut candidates = Vec::new();
                support(&votes, len, radius, &mut counts, &mut candidates);
                assert_eq!(counts, [0; 4]);
                assert_eq!(candidates.len(), len);
                for c in candidates {
                    let expected = votes
                        .iter()
                        .filter(|vote| {
                            let d = vote.start.abs_diff(c.start);
                            d.min(len - d) <= radius
                        })
                        .map(|v| v.offset)
                        .collect::<std::collections::HashSet<_>>();
                    assert_eq!(c.support, expected.len());
                }
            }
        }
    }
}
