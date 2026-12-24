use anyhow::{Result, ensure};
use circular_ref_based_aligner::{
    Mapping, Model, Outcome, PairResult, PlacementStatus, ReadResult, Record, Settings, Worker,
};

#[derive(Default)]
pub struct Recall {
    accepted: usize,
    retained: usize,
    no_seed_match: usize,
    frequency_limit: usize,
    candidate_pruning: usize,
    band_limit: usize,
    window_selection: usize,
    pair_selection: usize,
    work_limit: usize,
}

fn same(a: &Mapping, b: &Mapping) -> bool {
    a.reference == b.reference
        && a.strand == b.strand
        && a.start == b.start
        && a.span == b.span
        && a.score == b.score
}

fn paired_optimum(actual: &PairResult, exact: &PairResult) -> bool {
    exact.pairs.iter().any(|target| {
        actual.pairs.iter().any(|hit| {
            hit.score == target.score
                && hit.orientation == target.orientation
                && hit.fragment_length == target.fragment_length
                && same(
                    &actual.reads[0].placements[hit.first],
                    &exact.reads[0].placements[target.first],
                )
                && same(
                    &actual.reads[1].placements[hit.second],
                    &exact.reads[1].placements[target.second],
                )
        })
    })
}

impl Recall {
    pub fn single(
        &mut self,
        worker: &mut Worker<'_, Model>,
        read: &Record,
        actual: &ReadResult,
        exact: &ReadResult,
    ) -> Result<()> {
        ensure!(
            !exact.stats.work_limit_reached,
            "incomplete exhaustive search"
        );
        ensure!(
            actual.best_score <= exact.best_score,
            "fast score exceeds exhaustive score"
        );
        if exact.outcome != Outcome::Accepted {
            return Ok(());
        }
        self.accepted += 1;
        let targets = exact.placements.iter().take_while(|p| p.rank == 1);
        if targets
            .clone()
            .any(|p| actual.placements.iter().any(|a| same(a, p)))
        {
            self.retained += 1;
        } else if actual.stats.work_limit_reached {
            self.work_limit += 1;
        } else {
            let mut status = PlacementStatus::NoSeedMatch;
            for target in targets {
                status = status.max(worker.placement_status(
                    read,
                    target,
                    Settings::default().max_cells,
                )?);
            }
            ensure!(
                status != PlacementStatus::Retained,
                "replay recovered a missing single hit"
            );
            self.miss(status);
        }
        Ok(())
    }

    pub fn paired(
        &mut self,
        worker: &mut Worker<'_, Model>,
        reads: [&Record; 2],
        actual: &PairResult,
        exact: &PairResult,
    ) -> Result<()> {
        ensure!(
            exact.reads.iter().all(|r| !r.stats.work_limit_reached),
            "incomplete exhaustive pair search"
        );
        ensure!(
            actual.pairs.first().map(|p| p.score) <= exact.pairs.first().map(|p| p.score),
            "fast pair score exceeds exhaustive score"
        );
        if exact.pairs.is_empty() {
            return Ok(());
        }
        self.accepted += 1;
        if paired_optimum(actual, exact) {
            self.retained += 1;
        } else if actual.reads.iter().any(|r| r.stats.work_limit_reached) {
            self.work_limit += 1;
        } else {
            let mut statuses = [Vec::new(), Vec::new()];
            for i in 0..2 {
                for target in &exact.reads[i].placements {
                    let status = if actual.reads[i].placements.iter().any(|p| same(p, target)) {
                        PlacementStatus::Retained
                    } else {
                        worker.placement_status(reads[i], target, Settings::default().max_cells)?
                    };
                    statuses[i].push(status);
                }
            }
            // Each pair needs both mates. A single surviving optimum suffices across ties.
            let status = exact
                .pairs
                .iter()
                .map(|p| statuses[0][p.first].min(statuses[1][p.second]))
                .max()
                .unwrap();
            self.miss(status);
        }
        Ok(())
    }

    fn miss(&mut self, status: PlacementStatus) {
        match status {
            PlacementStatus::NoSeedMatch => self.no_seed_match += 1,
            PlacementStatus::FrequencyLimit => self.frequency_limit += 1,
            PlacementStatus::CandidatePruning => self.candidate_pruning += 1,
            PlacementStatus::BandLimit => self.band_limit += 1,
            PlacementStatus::WindowSelection => self.window_selection += 1,
            PlacementStatus::Retained => self.pair_selection += 1,
        }
    }

    pub fn print(&self) {
        let recall = if self.accepted == 0 {
            String::from("n/a")
        } else {
            format!("{:.4}", self.retained as f64 / self.accepted as f64)
        };
        println!(
            "exhaustive_accepted={} optimal_retained={} recall={recall} no_seed_match={} frequency_limit={} candidate_pruning={} band_limit={} window_selection={} pair_selection={} work_limit={}",
            self.accepted,
            self.retained,
            self.no_seed_match,
            self.frequency_limit,
            self.candidate_pruning,
            self.band_limit,
            self.window_selection,
            self.pair_selection,
            self.work_limit,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use circular_ref_based_aligner::{Library, Mapper, Orientation};

    const MODEL: Model = Model {
        match_score: 2,
        mismatch_score: -3,
        gap_open: 5,
        gap_extend: 1,
        min_score: 6,
    };

    fn mapper(exhaustive: bool) -> Mapper {
        let refs = ["a", "b"].map(|id| Record::new(id, "ACGCTTGAAGTC", None).unwrap());
        Mapper::new(
            refs.into(),
            Settings {
                k: 4,
                exhaustive,
                ..Settings::default()
            },
            None,
        )
        .unwrap()
    }

    fn library() -> Library {
        Library {
            orientations: vec![Orientation::FR],
            min_length: 8,
            max_length: 20,
            min_mate_score: 6,
            min_pair_score: 14,
            rescue_score: 8,
        }
    }

    #[test]
    fn pair_recall_requires_one_complete_tied_optimum() -> Result<()> {
        let first = Record::new("p/1", "ACGC", None)?;
        let second = Record::new("p/2", "TCAA", None)?;
        let seeded = mapper(false);
        let mut worker = seeded.worker(&MODEL);
        let mut actual = worker.map_pair(&first, &second, &library(), |_, _| 0)?;
        let oracle = mapper(true);
        let exact = oracle
            .worker(&MODEL)
            .map_pair(&first, &second, &library(), |_, _| 0)?;
        assert_eq!(exact.pairs.len(), 4);
        actual.pairs.drain(..3);
        assert!(paired_optimum(&actual, &exact));
        actual.pairs[0].fragment_length = 9;
        assert!(!paired_optimum(&actual, &exact));
        actual.pairs[0].fragment_length = 20;
        actual.pairs[0].orientation = Orientation::RF;
        assert!(!paired_optimum(&actual, &exact));
        actual.pairs[0].orientation = Orientation::FR;
        actual.pairs[0].score -= 1;
        assert!(!paired_optimum(&actual, &exact));
        actual.pairs[0].score += 1;
        actual.pairs[0].first = 0;
        assert!(!paired_optimum(&actual, &exact));
        let mut recall = Recall::default();
        recall.paired(&mut worker, [&first, &second], &actual, &exact)?;
        assert_eq!(
            (recall.accepted, recall.retained, recall.pair_selection),
            (1, 0, 1)
        );
        Ok(())
    }

    #[test]
    fn single_recall_counts_each_positive_once_and_rejects_incomplete_truth() -> Result<()> {
        let seeded = mapper(false);
        let oracle = mapper(true);
        let mut worker = seeded.worker(&MODEL);
        let mut recall = Recall::default();
        let read = Record::new("q", "ACGC", None)?;
        let mut exact = oracle.worker(&MODEL).map(&read)?;
        let mut actual = worker.map(&read)?;
        actual.placements.remove(0);
        recall.single(&mut worker, &read, &actual, &exact)?;
        actual.placements[0].reference = "elsewhere".into();
        assert!(
            !exact
                .placements
                .iter()
                .any(|p| same(p, &actual.placements[0]))
        );
        actual.stats.work_limit_reached = true;
        recall.single(&mut worker, &read, &actual, &exact)?;
        exact.stats.work_limit_reached = true;
        assert!(recall.single(&mut worker, &read, &actual, &exact).is_err());
        let negative = Record::new("q", "NNNN", None)?;
        let exact = oracle.worker(&MODEL).map(&negative)?;
        let actual = worker.map(&negative)?;
        recall.single(&mut worker, &negative, &actual, &exact)?;
        assert_eq!(
            (recall.accepted, recall.retained, recall.work_limit),
            (2, 1, 1)
        );
        Ok(())
    }
}
