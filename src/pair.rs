use std::collections::{BTreeMap, HashMap, HashSet};

use anyhow::{Context, Result, ensure};
use serde::Serialize;

use crate::alignment::{Alignment, Budget, Hit};
use crate::search::Search;
use crate::sequence::wrap_sub;
use crate::{Placement, ReadResult, Record, Scoring, Strand, Worker};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum Orientation {
    FR,
    RF,
    FF,
    RR,
}

impl Orientation {
    fn strands(self) -> [Strand; 2] {
        use Strand::{Forward, Reverse};
        match self {
            Self::FR => [Forward, Reverse],
            Self::RF => [Reverse, Forward],
            Self::FF => [Forward, Forward],
            Self::RR => [Reverse, Reverse],
        }
    }

    fn left(self) -> usize {
        usize::from(self.strands()[0] == Strand::Reverse)
    }
}

#[derive(Debug, Serialize)]
pub struct Library {
    pub orientations: Vec<Orientation>,
    pub min_length: usize,
    pub max_length: usize,
    pub min_mate_score: i64,
    pub min_pair_score: i64,
    pub rescue_score: i64,
}

impl Library {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.min_length > 0 && self.min_length <= self.max_length,
            "invalid fragment length range"
        );
        ensure!(!self.orientations.is_empty(), "missing library orientation");
        Ok(())
    }

    fn lengths(
        &self,
        left: Placement,
        right: Placement,
        len: usize,
    ) -> impl Iterator<Item = usize> {
        let min = self.min_length.max(left.span).max(right.span);
        let end = (right.start + right.span % len) % len;
        let delta = wrap_sub(end, left.start, len);
        let first = min.checked_add(wrap_sub(delta, min, len));
        std::iter::successors(first, move |d| d.checked_add(len))
            .take_while(|&d| d <= self.max_length)
    }

    fn choose(
        &self,
        searches: &[Search; 2],
        references: &[Record],
        bonus: &impl Fn(usize, Orientation) -> i64,
    ) -> Result<Decision> {
        let mut decision = Decision::default();
        for first in searches[0]
            .hits
            .iter()
            .take_while(|h| h.score >= self.min_mate_score)
        {
            for second in searches[1]
                .hits
                .iter()
                .take_while(|h| h.score >= self.min_mate_score)
            {
                let mates = [first.placement, second.placement];
                if mates[0].reference != mates[1].reference {
                    continue;
                }
                let Some(&orientation) = self
                    .orientations
                    .iter()
                    .find(|o| o.strands() == mates.map(|p| p.strand))
                else {
                    continue;
                };
                let len = references[mates[0].reference].bases().len();
                let left = orientation.left();
                for length in self.lengths(mates[left], mates[1 - left], len) {
                    decision.compatible = true;
                    let score = first
                        .score
                        .checked_add(second.score)
                        .and_then(|s| s.checked_add(bonus(length, orientation)))
                        .context("pair score overflow")?;
                    if score < self.min_pair_score || decision.best.is_some_and(|s| s > score) {
                        continue;
                    }
                    if decision.best != Some(score) {
                        decision.winners.clear();
                        decision.best = Some(score);
                    }
                    decision.winners.push(Winner {
                        mates,
                        length,
                        orientation,
                        score,
                        rescued: first.rescued || second.rescued,
                    });
                }
            }
        }
        Ok(decision)
    }
}

struct Winner {
    mates: [Placement; 2],
    length: usize,
    orientation: Orientation,
    score: i64,
    rescued: bool,
}

#[derive(Default)]
struct Decision {
    compatible: bool,
    best: Option<i64>,
    winners: Vec<Winner>,
}

#[derive(Debug, Serialize)]
pub struct PairPlacement {
    pub first: usize,
    pub second: usize,
    pub orientation: Orientation,
    pub fragment_length: usize,
    pub score: i64,
    pub tied: bool,
    pub rescued: bool,
}

#[derive(Debug, Serialize)]
pub struct PairResult {
    pub reads: [ReadResult; 2],
    pub pairs: Vec<PairPlacement>,
}

type Boundaries = BTreeMap<(usize, Strand, bool), BTreeMap<usize, usize>>;

fn right_starts(ends: &BTreeMap<usize, usize>, len: usize) -> Vec<usize> {
    let mut spans = vec![0; len];
    for (&end, &limit) in ends {
        let start = wrap_sub(end, limit, len);
        spans[start] = spans[start].max(limit);
        spans[0] = spans[0].max(limit.saturating_sub(len - start));
    }
    // Moving the start one base to the right shortens every active interval by one.
    for i in 1..len {
        spans[i] = spans[i].max(spans[i - 1].saturating_sub(1));
    }
    spans
}

impl<M: Scoring> Worker<'_, M> {
    pub fn map_pair(
        &mut self,
        first: &Record,
        second: &Record,
        library: &Library,
        bonus: impl Fn(usize, Orientation) -> i64,
    ) -> Result<PairResult> {
        library.validate()?;
        let reads = [first, second];
        let floors = reads.map(|r| self.model.min_score(r).min(library.min_mate_score));
        let mut searches = [
            self.search(first, floors[0])?,
            self.search(second, floors[1])?,
        ];
        let mut decision = library.choose(&searches, &self.mapper.references, &bonus)?;
        if !decision.compatible && !self.mapper.settings.exhaustive {
            let targets = [0, 1].map(|i| self.rescue_targets(&searches[1 - i], i, library));
            for (i, boundaries) in targets.into_iter().enumerate() {
                if !boundaries.is_empty()
                    && !(searches[i].stats.exhaustive && !searches[i].stats.work_limit_reached)
                {
                    self.rescue(reads[i], &mut searches[i], boundaries, floors[i])?;
                }
            }
            decision = library.choose(&searches, &self.mapper.references, &bonus)?;
        }
        let selected = [0, 1].map(|i| {
            decision
                .winners
                .iter()
                .map(|w| w.mates[i])
                .collect::<HashSet<_>>()
        });
        let indices = [0, 1].map(|i| {
            searches[i]
                .hits
                .iter()
                .map(|h| h.placement)
                .filter(|p| selected[i].contains(p))
                .enumerate()
                .map(|(index, p)| (p, index))
                .collect::<HashMap<_, _>>()
        });
        let tied = decision.winners.len() > 1;
        let pairs = decision
            .winners
            .into_iter()
            .map(|w| PairPlacement {
                first: indices[0][&w.mates[0]],
                second: indices[1][&w.mates[1]],
                orientation: w.orientation,
                fragment_length: w.length,
                score: w.score,
                tied,
                rescued: w.rescued,
            })
            .collect::<Vec<_>>();
        let [a, b] = searches;
        let reads = [
            self.report(
                first,
                a,
                Some(1),
                (!pairs.is_empty()).then_some(&selected[0]),
            )?,
            self.report(
                second,
                b,
                Some(2),
                (!pairs.is_empty()).then_some(&selected[1]),
            )?,
        ];
        Ok(PairResult { reads, pairs })
    }

    fn rescue_targets(&self, anchor: &Search, missing: usize, library: &Library) -> Boundaries {
        let mut targets = Boundaries::new();
        for hit in anchor
            .hits
            .iter()
            .take_while(|h| h.score >= library.rescue_score.max(library.min_mate_score))
        {
            let p = hit.placement;
            let len = self.mapper.references[p.reference].bases().len();
            let low = library.min_length.max(p.span);
            for &orientation in &library.orientations {
                if p.strand != orientation.strands()[1 - missing] || low > library.max_length {
                    continue;
                }
                let left = missing == orientation.left();
                let entry = targets
                    .entry((p.reference, orientation.strands()[missing], left))
                    .or_default();
                // For the same wrapped boundary, the longest fragment admits every shorter span.
                for d in (low..=library.max_length).rev().take(len) {
                    let pos = if left {
                        wrap_sub((p.start + p.span % len) % len, d, len)
                    } else {
                        (p.start + d % len) % len
                    };
                    let limit = d.min(self.mapper.settings.max_span.unwrap_or(len));
                    let cap = entry.entry(pos).or_default();
                    *cap = (*cap).max(limit);
                }
            }
        }
        targets
    }

    fn rescue(
        &mut self,
        read: &Record,
        search: &mut Search,
        targets: Boundaries,
        floor: i64,
    ) -> Result<()> {
        search.stats.rescue_attempted = true;
        let mut budget = Budget {
            used: search.stats.cells,
            limit: self.mapper.settings.max_cells,
        };
        let mut hits = Vec::new();
        for ((reference_id, strand, left), boundaries) in targets {
            let reference = &self.mapper.references[reference_id];
            let len = reference.bases().len();
            let alignment = Alignment {
                query: read.oriented(strand),
                reference,
                reference_id,
                model: self.model,
            };
            let starts: Vec<_> = if left {
                boundaries.iter().map(|(&pos, &cap)| (pos, cap)).collect()
            } else {
                right_starts(&boundaries, len)
                    .into_iter()
                    .enumerate()
                    .filter(|&(_, span)| span != 0)
                    .collect()
            };
            let columns = starts.iter().try_fold(0usize, |sum, &(_, span)| {
                sum.checked_add(span.checked_add(1)?)
            });
            let available = (budget.limit - budget.used) / (read.bases().len() + 1);
            if columns.is_none_or(|total| total > available) {
                search.stats.work_limit_reached = true;
                return Ok(());
            }
            for (start, span) in starts {
                alignment.fixed_start(start, span, &mut self.rows, &mut budget, |hit| {
                    let p = hit.placement;
                    let end = (p.start + p.span % len) % len;
                    if (left || boundaries.get(&end).is_some_and(|&cap| p.span <= cap))
                        && hit.score >= floor
                    {
                        hits.push(Hit {
                            rescued: true,
                            ..hit
                        });
                    }
                })?;
            }
            search.stats.cells = budget.used;
        }
        search.hits.extend(hits);
        search.rank(floor);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn right_starts_match_enumeration_across_multiple_revolutions() {
        for len in 1..=12 {
            for cap in 1..=3 * len {
                for offset in 0..len {
                    let ends =
                        BTreeMap::from([(0, cap), (offset, cap / 2 + 1), (len - 1, cap + 2)]);
                    let mut expected = vec![0; len];
                    for (&end, &limit) in &ends {
                        for span in 1..=limit {
                            let start = wrap_sub(end, span, len);
                            expected[start] = expected[start].max(span);
                        }
                    }
                    assert_eq!(right_starts(&ends, len), expected);
                }
            }
        }
    }
}
