use std::collections::BTreeMap;

use anyhow::{Context, Result, ensure};
use serde::Serialize;

use crate::alignment::{Alignment, Budget, Hit};
use crate::search::Search;
use crate::sequence::wrap_sub;
use crate::{Placement, ReadResult, Record, Scoring, Strand, WorkLimit, Worker};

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

    fn allowed(&self) -> impl Iterator<Item = Orientation> {
        use Orientation::*;
        [FR, RF, FF, RR]
            .into_iter()
            .filter(|o| self.orientations.contains(o))
    }

    fn candidate_ends(
        &self,
        left: Placement,
        len: usize,
        ends: &[(usize, usize, usize)],
    ) -> impl Iterator<Item = usize> {
        let low = self.min_length.max(left.span);
        let start = (left.start + low % len) % len;
        let stop = start + len.min(self.max_length - low + 1);
        let boundary = |pos| ends.partition_point(|&(r, end, _)| (r, end) < (left.reference, pos));
        let first = &ends[boundary(start)..boundary(stop.min(len))];
        let wrapped = if stop > len {
            &ends[boundary(0)..boundary(stop - len)]
        } else {
            &[]
        };
        first.iter().chain(wrapped).map(|&(_, _, index)| index)
    }

    fn lengths(
        &self,
        left: Placement,
        right: Placement,
        len: usize,
        checks: &mut usize,
    ) -> Result<impl Iterator<Item = usize>> {
        let min = self.min_length.max(left.span).max(right.span);
        let delta = wrap_sub(right.wrapped_end(len), left.start, len);
        let first = min
            .checked_add(wrap_sub(delta, min, len))
            .filter(|&d| d <= self.max_length);
        // Charge the comparison even when the right span rules out every length.
        let cost = first.map_or(1, |d| 1 + (self.max_length - d) / len);
        *checks = checks.checked_sub(cost).ok_or(WorkLimit::PairChecks)?;
        Ok(std::iter::successors(first, move |d| d.checked_add(len)).take(cost))
    }

    fn choose(
        &self,
        searches: &[Search; 2],
        references: &[Record],
        bonus: &impl Fn(usize, Orientation) -> i64,
        checks: &mut usize,
        max_pairs: usize,
    ) -> Result<Decision> {
        let mut decision = Decision::default();
        let mut ends = Vec::new();
        for orientation in self.allowed() {
            let left = orientation.left();
            let right = 1 - left;
            let eligible = |i: usize| {
                searches[i]
                    .hits
                    .iter()
                    .enumerate()
                    .take_while(|(_, h)| h.score >= self.min_mate_score)
                    .filter(move |(_, h)| {
                        h.placement.strand == orientation.strands()[i]
                            && h.placement.span <= self.max_length
                    })
            };
            ends.clear();
            for (index, hit) in eligible(right) {
                let p = hit.placement;
                let len = references[p.reference].bases().len();
                ends.push((p.reference, p.wrapped_end(len), index));
            }
            ends.sort_unstable();
            for (i, a) in eligible(left) {
                let p = a.placement;
                let len = references[p.reference].bases().len();
                for j in self.candidate_ends(p, len, &ends) {
                    let b = &searches[right].hits[j];
                    let [first, second] = if left == 0 { [i, j] } else { [j, i] };
                    for length in self.lengths(p, b.placement, len, checks)? {
                        decision.compatible = true;
                        let score = a
                            .score
                            .checked_add(b.score)
                            .and_then(|s| s.checked_add(bonus(length, orientation)))
                            .context("pair score overflow")?;
                        if score < self.min_pair_score {
                            continue;
                        }
                        decision.consider(
                            PairPlacement {
                                first,
                                second,
                                orientation,
                                fragment_length: length,
                                score,
                                tied: false,
                                rescued: a.rescued || b.rescued,
                            },
                            max_pairs,
                        );
                    }
                }
            }
        }
        ensure!(!decision.overflowed, WorkLimit::Pairs);
        Ok(decision)
    }
}

#[derive(Default)]
struct Decision {
    compatible: bool,
    overflowed: bool,
    winners: Vec<PairPlacement>,
}

impl Decision {
    fn consider(&mut self, pair: PairPlacement, limit: usize) {
        if let Some(best) = self.winners.first() {
            if best.score > pair.score {
                return;
            }
            if best.score < pair.score {
                self.winners.clear();
                self.overflowed = false;
            }
        }
        // A later, higher score can replace an oversized provisional tie.
        if self.winners.len() == limit {
            self.overflowed = true;
        } else {
            self.winners.push(pair);
        }
    }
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

fn selected(indices: impl Iterator<Item = usize>) -> Vec<usize> {
    let mut indices: Vec<_> = indices.collect();
    indices.sort_unstable();
    indices.dedup();
    indices
}

type Boundaries = BTreeMap<(usize, Strand, bool), BTreeMap<usize, usize>>;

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
        let mut pairs = match self.choose_pairs(reads, &mut searches, floors, library, &bonus) {
            Ok(pairs) => pairs,
            Err(error) => {
                let limit = error.downcast::<WorkLimit>()?;
                for search in &mut searches {
                    search.stats.limit(limit);
                }
                Vec::new()
            }
        };
        pairs.sort_unstable_by_key(|p| (p.first, p.second, p.fragment_length));
        let first_hits = selected(pairs.iter().map(|p| p.first));
        let second_hits = selected(pairs.iter().map(|p| p.second));
        if !self.trace_fits(first, first_hits.iter().map(|&i| &searches[0].hits[i]))
            || !self.trace_fits(second, second_hits.iter().map(|&i| &searches[1].hits[i]))
        {
            pairs.clear();
            for search in &mut searches {
                search.stats.limit(WorkLimit::TraceCells);
            }
        }
        let tied = pairs.len() > 1;
        for pair in &mut pairs {
            pair.first = first_hits.binary_search(&pair.first).unwrap();
            pair.second = second_hits.binary_search(&pair.second).unwrap();
            pair.tied = tied;
        }
        let [a, b] = searches;
        let reads = [
            self.report(
                first,
                a,
                Some(1),
                (!pairs.is_empty()).then_some(first_hits.as_slice()),
            )?,
            self.report(
                second,
                b,
                Some(2),
                (!pairs.is_empty()).then_some(second_hits.as_slice()),
            )?,
        ];
        Ok(PairResult { reads, pairs })
    }

    fn choose_pairs(
        &mut self,
        reads: [&Record; 2],
        searches: &mut [Search; 2],
        floors: [i64; 2],
        library: &Library,
        bonus: &impl Fn(usize, Orientation) -> i64,
    ) -> Result<Vec<PairPlacement>> {
        let mapper = self.mapper;
        let mut checks = mapper.settings.max_pair_checks;
        let choose = |searches: &[Search; 2], checks: &mut usize| {
            library.choose(
                searches,
                &mapper.references,
                bonus,
                checks,
                mapper.settings.max_pairs,
            )
        };
        let decision = choose(searches, &mut checks)?;
        if decision.compatible || mapper.settings.exhaustive {
            return Ok(decision.winners);
        }
        let mut targets = [Boundaries::new(), Boundaries::new()];
        for i in 0..2 {
            if !searches[i].can_rescue() {
                continue;
            }
            let remaining = mapper.settings.max_cells - searches[i].stats.cells;
            let columns = remaining / (reads[i].bases().len() + 1);
            match self.rescue_targets(&searches[1 - i], i, library, columns, &mut checks)? {
                Some(bounds) => targets[i] = bounds,
                None => {
                    searches[i].stats.rescue_attempted = true;
                    searches[i].stats.limit(WorkLimit::Cells);
                }
            }
        }
        if targets.iter().all(Boundaries::is_empty) {
            return Ok(Vec::new());
        }
        for (i, boundaries) in targets.into_iter().enumerate() {
            if !boundaries.is_empty() {
                self.rescue(reads[i], &mut searches[i], boundaries, floors[i])?;
            }
        }
        Ok(choose(searches, &mut checks)?.winners)
    }

    fn rescue_targets(
        &self,
        anchor: &Search,
        missing: usize,
        library: &Library,
        mut columns: usize,
        checks: &mut usize,
    ) -> Result<Option<Boundaries>> {
        let mut targets = Some(Boundaries::new());
        for hit in anchor
            .hits
            .iter()
            .take_while(|h| h.score >= library.rescue_score.max(library.min_mate_score))
        {
            let p = hit.placement;
            let len = self.mapper.references[p.reference].bases().len();
            let low = library.min_length.max(p.span);
            for orientation in library.allowed() {
                if p.strand != orientation.strands()[1 - missing] || low > library.max_length {
                    continue;
                }
                // Charge the same range even if a different ordering of anchors
                // would have exhausted the cell budget earlier.
                let count = len.min(library.max_length - low + 1);
                *checks = checks.checked_sub(count).ok_or(WorkLimit::PairChecks)?;
                let Some(bounds) = &mut targets else { continue };
                let left = missing == orientation.left();
                let entry = bounds
                    .entry((p.reference, orientation.strands()[missing], left))
                    .or_default();
                // For the same wrapped boundary, the longest fragment admits every shorter span.
                for d in (low..=library.max_length).rev().take(count) {
                    let pos = if left {
                        wrap_sub(p.wrapped_end(len), d, len)
                    } else {
                        (p.start + d % len) % len
                    };
                    let limit = d.min(self.mapper.settings.max_span.unwrap_or(len));
                    let cap = entry.entry(pos).or_default();
                    let Some(remaining) = columns
                        .checked_sub(usize::from(*cap == 0))
                        .and_then(|n| n.checked_sub(limit.saturating_sub(*cap)))
                    else {
                        targets = None;
                        break;
                    };
                    columns = remaining;
                    *cap = (*cap).max(limit);
                }
            }
        }
        Ok(targets)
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
        for ((reference_id, strand, left), boundaries) in targets {
            let alignment = Alignment {
                query: read.oriented(strand),
                reference: &self.mapper.references[reference_id],
                reference_id,
                model: self.model,
            };
            for (position, span) in boundaries {
                let emit = |hit: Hit| {
                    search.record(
                        Hit {
                            rescued: true,
                            ..hit
                        },
                        floor,
                    )
                };
                if left {
                    alignment.fixed_start(position, span, &mut self.rows, &mut budget, emit)?;
                } else {
                    alignment.fixed_end(position, span, &mut self.rows, &mut budget, emit)?;
                }
            }
        }
        search.stats.cells = budget.used;
        search.rank(floor);
        Ok(())
    }
}
