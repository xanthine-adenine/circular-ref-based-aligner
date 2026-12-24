mod diagnostics;

pub use diagnostics::PlacementStatus;

use std::cmp::Reverse;
use std::collections::HashSet;
use std::path::Path;

use anyhow::{Result, ensure};
use serde::Serialize;

use crate::alignment::{Alignment, Budget, Hit, Rows, exhaustive};
use crate::index::{Index, digest};
use crate::votes::Votes;
use crate::{Record, Scoring, Strand};

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Settings {
    pub exhaustive: bool,
    pub k: usize,
    pub radius: usize,
    pub candidates: usize,
    pub band: usize,
    pub max_band: usize,
    pub max_span: Option<usize>,
    pub max_frequency: Option<usize>,
    pub max_occurrences: usize,
    pub max_cells: usize,
    pub max_trace_cells: usize,
    pub max_pair_checks: usize,
    pub max_pairs: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            exhaustive: false,
            k: 11,
            radius: 2,
            candidates: 8,
            band: 4,
            max_band: 16,
            max_span: None,
            max_frequency: None,
            max_occurrences: 10_000_000,
            max_cells: 10_000_000,
            max_trace_cells: 10_000_000,
            max_pair_checks: 10_000_000,
            max_pairs: 100_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    Accepted,
    BelowThreshold,
    NoSeedMatch,
    Unseedable,
    AllMatchesExcluded,
    BandLimitReached,
    WorkLimitReached,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WorkLimit {
    Occurrences,
    Cells,
    TraceCells,
    PairChecks,
    Pairs,
}

impl std::fmt::Display for WorkLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Occurrences => "seed occurrence limit reached",
            Self::Cells => "alignment work limit reached",
            Self::TraceCells => "traceback work limit reached",
            Self::PairChecks => "pair comparison limit reached",
            Self::Pairs => "pair output limit reached",
        })
    }
}

impl std::error::Error for WorkLimit {}

#[derive(Debug, Default, Serialize)]
pub struct Stats {
    pub occurrences: usize,
    pub seeds_excluded: usize,
    pub candidates_pruned: usize,
    pub windows: usize,
    pub band_edge: bool,
    pub exhaustive: bool,
    pub cells: usize,
    pub work_limit_reached: bool,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub limits_reached: Vec<WorkLimit>,
    pub rescue_attempted: bool,
}

impl Stats {
    pub(crate) fn limit(&mut self, limit: WorkLimit) {
        self.work_limit_reached = true;
        if !self.limits_reached.contains(&limit) {
            self.limits_reached.push(limit);
        }
    }
}

#[derive(Debug, Serialize)]
pub struct Mapping {
    pub reference: String,
    pub strand: Strand,
    pub start: usize,
    pub span: usize,
    pub cigar: String,
    pub score: i64,
    pub rank: usize,
    pub tied: bool,
    pub next_score: Option<i64>,
    pub rescued: bool,
}

#[derive(Debug, Serialize)]
pub struct ReadResult {
    pub read_id: String,
    pub mate: Option<u8>,
    pub outcome: Outcome,
    pub best_score: Option<i64>,
    pub placements: Vec<Mapping>,
    pub stats: Stats,
}

pub struct Mapper {
    pub(crate) references: Vec<Record>,
    pub(crate) settings: Settings,
    index: Option<Index>,
    digest: [u8; 32],
}

impl Mapper {
    pub fn new(references: Vec<Record>, settings: Settings, cache: Option<&Path>) -> Result<Self> {
        ensure!(!references.is_empty(), "no references");
        let mut ids = HashSet::new();
        for reference in &references {
            ensure!(
                ids.insert(reference.id()),
                "duplicate reference ID {}",
                reference.id()
            );
        }
        ensure!(settings.max_span != Some(0), "max span must be positive");
        ensure!(
            settings.max_occurrences > 0,
            "max occurrences must be positive"
        );
        ensure!(settings.max_cells > 0, "max cells must be positive");
        ensure!(
            settings.max_trace_cells > 0,
            "max trace cells must be positive"
        );
        ensure!(
            settings.max_pair_checks > 0,
            "max pair checks must be positive"
        );
        ensure!(settings.max_pairs > 0, "max pairs must be positive");
        let digest = digest(&references);
        let index = if settings.exhaustive {
            None
        } else {
            ensure!(settings.candidates > 0, "candidate count must be positive");
            ensure!(
                settings.radius <= settings.band && settings.band <= settings.max_band,
                "require radius <= band <= max band"
            );
            Some(Index::open(&references, settings.k, &digest, cache)?)
        };
        Ok(Self {
            references,
            settings,
            index,
            digest,
        })
    }

    pub fn digest(&self) -> String {
        self.digest.iter().map(|b| format!("{b:02x}")).collect()
    }

    pub fn index_digest(&self) -> Option<String> {
        self.index.as_ref().map(|index| index.digest(&self.digest))
    }

    pub fn worker<'a, M: Scoring>(&'a self, model: &'a M) -> Worker<'a, M> {
        Worker {
            mapper: self,
            model,
            rows: Rows::default(),
            votes: Votes::default(),
        }
    }
}

pub struct Worker<'a, M> {
    pub(crate) mapper: &'a Mapper,
    pub(crate) model: &'a M,
    pub(crate) rows: Rows,
    votes: Votes,
}

pub(crate) struct Search {
    pub hits: Vec<Hit>,
    pub stats: Stats,
    outcome: Outcome,
    filtered: Option<i64>,
}

impl Search {
    pub fn can_rescue(&self) -> bool {
        if self.stats.work_limit_reached {
            // A failed fallback preflight spends nothing. After a partial seeded
            // search the remaining budget can depend on the order of tied starts.
            return self.outcome == Outcome::Unseedable && self.stats.cells == 0;
        }
        !self.stats.exhaustive
    }

    pub fn record(&mut self, hit: Hit, floor: i64) {
        if hit.score >= floor {
            self.hits.push(hit);
        } else {
            self.filtered = self.filtered.max(Some(hit.score));
        }
    }

    pub fn rank(&mut self, floor: i64) {
        self.hits
            .sort_unstable_by_key(|h| (h.placement, Reverse(h.score), h.rescued, h.band));
        self.hits.dedup_by_key(|h| h.placement);
        self.hits
            .sort_unstable_by_key(|h| (Reverse(h.score), h.placement));
        let count = self.hits.partition_point(|h| h.score >= floor);
        if let Some(hit) = self.hits.get(count) {
            self.filtered = self.filtered.max(Some(hit.score));
            self.hits.truncate(count);
        }
    }
}

impl<M: Scoring> Worker<'_, M> {
    pub fn map(&mut self, read: &Record) -> Result<ReadResult> {
        let search = self.search(read, self.model.min_score(read))?;
        self.report(read, search, None, None)
    }

    fn check_read(&self, read: &Record) -> Result<()> {
        ensure!(
            !self.model.requires_qualities() || read.qualities().is_some(),
            "scoring model requires qualities for {}",
            read.id()
        );
        Ok(())
    }

    pub(crate) fn search(&mut self, read: &Record, floor: i64) -> Result<Search> {
        self.check_read(read)?;
        let mut search = Search {
            hits: Vec::new(),
            stats: Stats::default(),
            outcome: Outcome::BelowThreshold,
            filtered: None,
        };
        let mut budget = Budget {
            used: 0,
            limit: self.mapper.settings.max_cells,
        };
        let result = self.locate(read, floor, &mut search, &mut budget);
        search.stats.cells = budget.used;
        match result {
            Ok(()) => search.rank(floor),
            Err(error) => {
                let limit = error.downcast::<WorkLimit>()?;
                search.hits.clear();
                search.filtered = None;
                search.stats.limit(limit);
                if search.outcome != Outcome::Unseedable {
                    search.outcome = Outcome::WorkLimitReached;
                }
            }
        }
        Ok(search)
    }

    fn locate(
        &mut self,
        read: &Record,
        floor: i64,
        search: &mut Search,
        budget: &mut Budget,
    ) -> Result<()> {
        let settings = self.mapper.settings;
        let references = &self.mapper.references;
        if let Some(index) = &self.mapper.index {
            let result = self.votes.collect(
                read,
                references,
                index,
                settings.max_frequency,
                settings.max_occurrences,
                settings.radius,
            );
            search.stats.seeds_excluded = self.votes.excluded;
            search.stats.occurrences = self.votes.occurrences;
            result?;
            if self.votes.seedable {
                if self.votes.occurrences == 0 {
                    search.outcome = if self.votes.excluded > 0 {
                        Outcome::AllMatchesExcluded
                    } else {
                        Outcome::NoSeedMatch
                    };
                    return Ok(());
                }
                let keep = self.votes.rank(settings.candidates);
                search.stats.candidates_pruned = self.votes.candidates.len() - keep;
                for c in &self.votes.candidates[..keep] {
                    let reference = &references[c.reference];
                    let alignment = Alignment {
                        query: read.oriented(c.strand),
                        reference,
                        reference_id: c.reference,
                        model: self.model,
                    };
                    let winners = alignment.verify(
                        c.start,
                        settings.max_span.unwrap_or(reference.bases().len()),
                        settings.band..=settings.max_band,
                        &mut self.rows,
                        budget,
                    )?;
                    search.stats.windows += 1;
                    search.stats.band_edge |= winners.edge;
                    search.hits.extend(winners.hits);
                }
                if search.hits.is_empty() {
                    search.outcome = Outcome::BandLimitReached;
                }
                return Ok(());
            }
            search.outcome = Outcome::Unseedable;
        }

        search.stats.exhaustive = true;
        exhaustive(
            references,
            read,
            self.model,
            settings.max_span,
            &mut self.rows,
            budget,
            |hit| search.record(hit, floor),
        )?;
        search.outcome = Outcome::BelowThreshold;
        Ok(())
    }

    pub(crate) fn trace_fits<'a>(
        &self,
        read: &Record,
        mut hits: impl Iterator<Item = &'a Hit>,
    ) -> bool {
        let mut columns = self.mapper.settings.max_trace_cells / (read.bases().len() + 1);
        hits.all(|hit| {
            let width = hit.band.map_or(hit.placement.span, |(h, _)| 2 * h);
            if width >= columns {
                return false;
            }
            columns -= width + 1;
            true
        })
    }

    pub(crate) fn report(
        &mut self,
        read: &Record,
        mut search: Search,
        mate: Option<u8>,
        selected: Option<&[usize]>,
    ) -> Result<ReadResult> {
        let min_score = self.model.min_score(read);
        let best_score = search.hits.first().map(|h| h.score).or(search.filtered);
        let mut hits = search.hits.as_slice();
        if selected.is_none() {
            hits = &hits[..hits.partition_point(|h| h.score >= min_score)];
            if !self.trace_fits(read, hits.iter()) {
                search.stats.limit(WorkLimit::TraceCells);
                return Ok(ReadResult {
                    read_id: read.id().to_owned(),
                    mate,
                    outcome: Outcome::WorkLimitReached,
                    best_score,
                    placements: Vec::new(),
                    stats: search.stats,
                });
            }
        }
        let mut placements = Vec::new();
        let mut index = 0;
        for group in hits.chunk_by(|a, b| a.score == b.score) {
            let next = index + group.len();
            let next_score = search.hits.get(next).map(|h| h.score).or(search.filtered);
            for (offset, &hit) in group.iter().enumerate() {
                let p = hit.placement;
                if selected.is_some_and(|indices| indices.binary_search(&(index + offset)).is_err())
                {
                    continue;
                }
                let alignment = Alignment {
                    query: read.oriented(p.strand),
                    reference: &self.mapper.references[p.reference],
                    reference_id: p.reference,
                    model: self.model,
                };
                placements.push(Mapping {
                    reference: alignment.reference.id().to_owned(),
                    strand: p.strand,
                    start: p.start,
                    span: p.span,
                    cigar: alignment.cigar(hit, &mut self.rows)?,
                    score: hit.score,
                    rank: index + 1,
                    tied: group.len() > 1,
                    next_score,
                    rescued: hit.rescued,
                });
            }
            index = next;
        }
        Ok(ReadResult {
            read_id: read.id().to_owned(),
            mate,
            outcome: if !placements.is_empty() {
                Outcome::Accepted
            } else if best_score.is_some() {
                Outcome::BelowThreshold
            } else {
                search.outcome
            },
            best_score,
            placements,
            stats: search.stats,
        })
    }
}
