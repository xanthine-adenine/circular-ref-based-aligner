use anyhow::{Context, Result, ensure};

use super::{Mapping, Worker};
use crate::alignment::{Alignment, Budget};
use crate::{Placement, Record, Scoring};

/// Ordered by the stage reached by an exhaustive placement in the seeded search.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum PlacementStatus {
    NoSeedMatch,
    FrequencyLimit,
    CandidatePruning,
    BandLimit,
    WindowSelection,
    Retained,
}

impl<M: Scoring> Worker<'_, M> {
    /// Replay an exhaustive placement under the same model and span limit, before
    /// pairing or rescue. The replay has its own cell budget because it also
    /// scores discarded windows. Check the original search for work limits first.
    pub fn placement_status(
        &mut self,
        read: &Record,
        target: &Mapping,
        max_cells: usize,
    ) -> Result<PlacementStatus> {
        use PlacementStatus::*;
        let settings = self.mapper.settings;
        let references = &self.mapper.references;
        let reference_id = references
            .iter()
            .position(|r| r.id() == target.reference)
            .context("unknown reference for placement")?;
        let reference = &references[reference_id];
        let len = reference.bases().len();
        let span = settings.max_span.unwrap_or(len);
        ensure!(
            target.start < len && (1..=span).contains(&target.span),
            "placement outside search limits"
        );
        self.check_read(read)?;
        let Some(index) = &self.mapper.index else {
            return Ok(Retained);
        };
        let placement = Placement {
            reference: reference_id,
            strand: target.strand,
            start: target.start,
            span: target.span,
        };
        let alignment = Alignment {
            query: read.oriented(target.strand),
            reference,
            reference_id,
            model: self.model,
        };
        let mut budget = Budget {
            used: 0,
            limit: max_cells,
        };
        let mut status = NoSeedMatch;
        let mut frequency = settings.max_frequency;
        loop {
            self.votes.collect(
                read,
                references,
                index,
                frequency,
                settings.max_occurrences,
                settings.radius,
            )?;
            if !self.votes.seedable {
                return Ok(Retained);
            }
            let keep = self.votes.rank(settings.candidates);
            for (i, c) in self.votes.candidates.iter().enumerate() {
                if c.reference != reference_id || c.strand != target.strand {
                    continue;
                }
                status = status.max(BandLimit);
                let distance = c.start.abs_diff(target.start);
                if distance.min(len - distance) > settings.max_band {
                    continue;
                }
                let winners = alignment.verify(
                    c.start,
                    span,
                    settings.band..=settings.max_band,
                    &mut self.rows,
                    &mut budget,
                )?;
                if winners
                    .hits
                    .iter()
                    .any(|h| h.placement == placement && h.score == target.score)
                {
                    return Ok(if frequency != settings.max_frequency {
                        FrequencyLimit
                    } else if i >= keep {
                        CandidatePruning
                    } else {
                        Retained
                    });
                }
                if i >= keep || frequency != settings.max_frequency || status == WindowSelection {
                    continue;
                }
                let Some((width, _)) = winners
                    .hits
                    .first()
                    .filter(|h| h.score > target.score)
                    .and_then(|h| h.band)
                else {
                    continue;
                };
                if alignment.band_score(c.start, width, placement, &mut self.rows, &mut budget)?
                    == Some(target.score)
                {
                    status = WindowSelection;
                }
            }
            if self.votes.excluded == 0 {
                return Ok(status);
            }
            frequency = None;
        }
    }
}
