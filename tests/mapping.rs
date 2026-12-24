use circular_ref_based_aligner::{
    Gap, Mapper, Model, Outcome, PlacementStatus, Record, Scoring, Settings, Site, Strand,
    WorkLimit,
};

const MODEL: Model = Model {
    match_score: 2,
    mismatch_score: -3,
    gap_open: 4,
    gap_extend: 1,
    min_score: 1,
};

fn reference(s: &str) -> Record {
    Record::new("circle", s, None).unwrap()
}

fn settings() -> Settings {
    Settings {
        k: 2,
        radius: 1,
        band: 1,
        max_band: 3,
        ..Settings::default()
    }
}

#[test]
fn hundred_base_read_at_970() {
    let mut seed = 7321u32;
    let bases = (0..1000)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(seed >> 30) as usize]
        })
        .collect::<Vec<_>>();
    let read = Record::new("origin", [&bases[970..], &bases[..70]].concat(), None).unwrap();
    let mapper = Mapper::new(
        vec![Record::new("r", bases, None).unwrap()],
        Settings::default(),
        None,
    )
    .unwrap();
    let result = mapper.worker(&MODEL).map(&read).unwrap();
    let p = &result.placements[0];
    assert_eq!(
        (p.strand, p.start, p.span, p.cigar.as_str(), p.score),
        (Strand::Forward, 970, 100, "100M", 200)
    );
    assert_eq!(result.stats.occurrences, 101 - Settings::default().k);
    assert_eq!(result.stats.windows, 1);
    assert!(!result.stats.band_edge);
}

#[test]
fn tied_starts_and_identical_references_survive_cutoff() {
    let opts = Settings {
        candidates: 1,
        ..settings()
    };
    let mut references = vec![reference("ACACAC")];
    references.push(Record::new("copy", "ACACAC", None).unwrap());
    let mapper = Mapper::new(references, opts, None).unwrap();
    let result = mapper.worker(&MODEL).map(&reference("ACAC")).unwrap();
    assert_eq!(result.placements.len(), 6);
    assert!(
        result
            .placements
            .iter()
            .all(|p| p.score == 8 && p.rank == 1 && p.tied)
    );
    assert_eq!(result.stats.windows, 6);
    assert_eq!(result.stats.candidates_pruned, 0);
    assert!(Mapper::new(vec![reference("A"), reference("C")], opts, None).is_err());
}

#[test]
fn distinct_search_outcomes_and_no_partial_ties() {
    let run = |opts, read| {
        Mapper::new(vec![reference("AAAAAA")], opts, None)
            .unwrap()
            .worker(&MODEL)
            .map(&reference(read))
            .unwrap()
    };
    assert_eq!(run(settings(), "CCCC").outcome, Outcome::NoSeedMatch);
    let excluded = run(
        Settings {
            max_frequency: Some(3),
            ..settings()
        },
        "AAAA",
    );
    assert_eq!(excluded.outcome, Outcome::AllMatchesExcluded);
    assert_eq!(excluded.stats.seeds_excluded, 3);
    let tiny = Settings {
        max_cells: 16,
        ..settings()
    };
    let limited = run(tiny, "AAAA");
    assert_eq!(limited.outcome, Outcome::WorkLimitReached);
    assert!(limited.placements.is_empty());
    assert_eq!(run(tiny, "N").outcome, Outcome::Unseedable);
    let fallback = run(settings(), "A");
    assert_eq!(fallback.outcome, Outcome::Accepted);
    assert!(fallback.stats.exhaustive);
    assert_eq!(run(settings(), "NN").outcome, Outcome::BelowThreshold);
}

#[test]
fn seed_and_traceback_limits_do_not_split_ties() {
    let opts = Settings {
        max_occurrences: 18,
        max_trace_cells: 90,
        ..settings()
    };
    let run = |settings| {
        Mapper::new(
            vec![
                reference("ACACAC"),
                Record::new("copy", "ACACAC", None).unwrap(),
            ],
            settings,
            None,
        )
        .unwrap()
        .worker(&MODEL)
        .map(&reference("ACAC"))
        .unwrap()
    };
    let complete = run(opts);
    assert_eq!(complete.placements.len(), 6);
    assert!(!complete.stats.work_limit_reached);

    let seed = run(Settings {
        max_occurrences: 17,
        ..opts
    });
    assert_eq!(seed.outcome, Outcome::WorkLimitReached);
    assert_eq!(seed.stats.limits_reached, [WorkLimit::Occurrences]);
    assert_eq!(seed.stats.occurrences, 12);
    assert_eq!(seed.stats.cells, 0);
    assert!(seed.placements.is_empty());
    let excluded = run(Settings {
        max_frequency: Some(5),
        max_occurrences: 1,
        ..opts
    });
    assert_eq!(excluded.outcome, Outcome::AllMatchesExcluded);
    assert!(!excluded.stats.work_limit_reached);

    let trace = run(Settings {
        max_trace_cells: 89,
        ..opts
    });
    assert_eq!(trace.outcome, Outcome::WorkLimitReached);
    assert_eq!(trace.stats.limits_reached, [WorkLimit::TraceCells]);
    assert_eq!(trace.best_score, Some(8));
    assert!(trace.placements.is_empty());
}

#[test]
fn replay_distinguishes_missing_seeds_band_limits_and_window_selection() {
    let refs = vec![reference("ACGCTTGAAGTC")];
    let opts = Settings {
        k: 4,
        radius: 0,
        band: 0,
        max_band: 0,
        ..settings()
    };
    let exact = Mapper::new(
        refs.clone(),
        Settings {
            exhaustive: true,
            ..opts
        },
        None,
    )
    .unwrap();
    let narrow = Mapper::new(refs.clone(), opts, None).unwrap();
    let wide = Mapper::new(
        refs,
        Settings {
            band: 1,
            max_band: 2,
            ..opts
        },
        None,
    )
    .unwrap();
    let mut oracle = exact.worker(&MODEL);
    let mut worker = narrow.worker(&MODEL);
    for (bases, expected) in [
        ("ACGT", PlacementStatus::NoSeedMatch),
        ("ACGACTTG", PlacementStatus::BandLimit),
        ("ACGCT", PlacementStatus::Retained),
        ("ACG", PlacementStatus::Retained),
    ] {
        let read = reference(bases);
        let target = &oracle.map(&read).unwrap().placements[0];
        assert_eq!(
            worker
                .placement_status(&read, target, Settings::default().max_cells)
                .unwrap(),
            expected
        );
    }
    let read = reference("ACGCT");
    let exact = oracle.map(&read).unwrap();
    let shorter = exact
        .placements
        .iter()
        .find(|p| p.start == 0 && p.span == 4 && p.strand == Strand::Forward)
        .unwrap();
    assert_eq!(
        worker
            .placement_status(&read, shorter, Settings::default().max_cells)
            .unwrap(),
        PlacementStatus::BandLimit
    );
    let mut wide = wide.worker(&MODEL);
    assert_eq!(
        wide.placement_status(&read, shorter, Settings::default().max_cells)
            .unwrap(),
        PlacementStatus::WindowSelection
    );
    assert_eq!(wide.map(&read).unwrap().best_score, Some(10));
}

#[test]
fn replay_checks_discarded_candidates_and_excluded_seeds() {
    let refs = vec![
        reference("ACGAACGGACAG"),
        Record::new("decoy", "ACGTACGGTTTT", None).unwrap(),
    ];
    let read = reference("ACGTACGGTCAG");
    let opts = Settings {
        k: 4,
        candidates: 1,
        radius: 0,
        band: 0,
        max_band: 0,
        ..settings()
    };
    let oracle = Mapper::new(
        refs.clone(),
        Settings {
            exhaustive: true,
            ..opts
        },
        None,
    )
    .unwrap();
    let target = &oracle.worker(&MODEL).map(&read).unwrap().placements[0];
    assert_eq!((target.reference.as_str(), target.score), ("circle", 14));
    for (max_frequency, expected) in [
        (None, PlacementStatus::CandidatePruning),
        (Some(0), PlacementStatus::FrequencyLimit),
    ] {
        let mapper = Mapper::new(
            refs.clone(),
            Settings {
                max_frequency,
                ..opts
            },
            None,
        )
        .unwrap();
        let mut worker = mapper.worker(&MODEL);
        assert!(worker.map(&read).unwrap().best_score < Some(target.score));
        assert_eq!(
            worker
                .placement_status(&read, target, Settings::default().max_cells)
                .unwrap(),
            expected
        );
    }
}

#[test]
fn a_budget_that_fits_one_of_two_tied_references_reports_neither() {
    let refs = vec![
        reference("ACTGACGC"),
        Record::new("other", "ACTGACGC", None).unwrap(),
    ];
    let opts = Settings {
        k: 4,
        max_cells: 15,
        ..settings()
    };
    let mapper = Mapper::new(refs, opts, None).unwrap();
    let result = mapper.worker(&MODEL).map(&reference("ACTG")).unwrap();
    assert_eq!(result.stats.windows, 1);
    assert_eq!(result.outcome, Outcome::WorkLimitReached);
    assert!(result.best_score.is_none());
    assert!(result.placements.is_empty());
}

#[test]
fn recovers_equal_scores_at_one_endpoint_from_different_starts() {
    let opts = Settings {
        k: 1,
        max_band: 1,
        ..settings()
    };
    let model = Model {
        gap_open: 1,
        mismatch_score: -1,
        ..MODEL
    };
    let mapper = Mapper::new(vec![reference("TTATTTTT")], opts, None).unwrap();
    let result = mapper.worker(&model).map(&reference("CA")).unwrap();
    let mut forward = result
        .placements
        .iter()
        .filter(|p| p.strand == Strand::Forward)
        .map(|p| (p.start, p.span, p.score))
        .collect::<Vec<_>>();
    forward.sort_unstable();
    assert_eq!(forward, [(1, 2, 1), (2, 1, 1)]);
    assert!(result.stats.band_edge);
}

#[test]
fn span_cap_applies_during_search_and_widening() {
    let read = reference("ACTCG");
    for exhaustive in [true, false] {
        for (span, expected) in [(5, 10), (4, 4)] {
            let opts = Settings {
                exhaustive,
                max_span: Some(span),
                radius: 0,
                band: 0,
                ..settings()
            };
            let mapper = Mapper::new(vec![reference("CGACT")], opts, None).unwrap();
            let result = mapper.worker(&MODEL).map(&read).unwrap();
            assert_eq!(result.best_score, Some(expected));
            assert!(result.placements.iter().all(|p| p.span <= span));
            assert!(!result.stats.band_edge);
        }
    }
    let mapper = Mapper::new(
        vec![reference("ACT")],
        Settings {
            max_span: Some(6),
            ..settings()
        },
        None,
    )
    .unwrap();
    let result = mapper.worker(&MODEL).map(&reference("ACTACT")).unwrap();
    assert_eq!(result.placements[0].span, 6);
    assert_eq!(result.placements[0].score, 12);
}

struct QualityModel {
    weights: Vec<i64>,
}

impl Scoring for QualityModel {
    fn requires_qualities(&self) -> bool {
        true
    }

    fn substitution(&self, site: Site<'_>) -> i64 {
        if site.query.base(site.offset) == site.reference.bases()[site.position] {
            self.weights[site.position] * i64::from(site.query.quality(site.offset).unwrap())
        } else {
            -10
        }
    }

    fn gap_cost(&self, site: Site<'_>, _gap: Gap, opening: bool) -> i64 {
        self.weights[site.position] + if opening { 6 } else { 1 }
    }

    fn min_score(&self, _: &Record) -> i64 {
        1
    }
}

#[test]
fn rotating_annotations_and_reversing_qualities_preserve_results() {
    let mut bases = b"CTACGCTAA".to_vec();
    let mut model = QualityModel {
        weights: vec![3, 1, 2, 4, 1, 3, 2, 1, 5],
    };
    let read = Record::new("f", "AACT", Some(vec![1, 3, 2, 4])).unwrap();
    let reverse = Record::new("r", "AGTT", Some(vec![4, 2, 3, 1])).unwrap();
    for exhaustive in [true, false] {
        let mut expected = None;
        for rotation in 0..bases.len() {
            let mapper = Mapper::new(
                vec![Record::new("r", bases.clone(), None).unwrap()],
                Settings {
                    exhaustive,
                    ..settings()
                },
                None,
            )
            .unwrap();
            let mut worker = mapper.worker(&model);
            assert!(worker.map(&reference("AACT")).is_err());
            for (query, swapped) in [(&read, false), (&reverse, true)] {
                let result = worker.map(query).unwrap();
                assert_eq!(result.best_score, Some(26));
                let mut values = result
                    .placements
                    .iter()
                    .map(|p| {
                        (
                            (p.start + rotation) % bases.len(),
                            (p.strand == Strand::Reverse) ^ swapped,
                            p.span,
                            p.score,
                            p.tied,
                            p.cigar.clone(),
                        )
                    })
                    .collect::<Vec<_>>();
                values.sort();
                assert_eq!(&values, expected.get_or_insert_with(|| values.clone()));
            }
            bases.rotate_left(1);
            model.weights.rotate_left(1);
        }
    }
}
