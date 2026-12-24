use circular_ref_based_aligner::{
    Library, Mapper, Model, Orientation, Outcome, Record, Settings, Strand, WorkLimit,
};

const SCORE: Model = Model {
    match_score: 2,
    mismatch_score: -3,
    gap_open: 5,
    gap_extend: 1,
    min_score: 7,
};

fn read(s: &str) -> Record {
    Record::new("pair", s, None).unwrap()
}

fn library() -> Library {
    Library {
        orientations: vec![Orientation::FR, Orientation::RF],
        min_length: 8,
        max_length: 8,
        min_mate_score: 6,
        min_pair_score: 14,
        rescue_score: 8,
    }
}

fn options() -> Settings {
    Settings {
        k: 4,
        radius: 0,
        band: 1,
        max_band: 1,
        max_cells: 300,
        ..Settings::default()
    }
}

fn inward(length: usize, min_score: i64) -> Library {
    Library {
        orientations: vec![Orientation::FR],
        min_length: length,
        max_length: length,
        min_mate_score: min_score,
        min_pair_score: 2 * min_score,
        rescue_score: min_score,
    }
}

#[test]
fn interrupted_seed_search_cannot_fund_rescue_from_tie_order() {
    let settings = Settings {
        k: 2,
        max_band: 2,
        max_cells: 28,
        ..options()
    };
    let model = Model {
        min_score: 1,
        ..SCORE
    };
    let mut bases = b"ACGCTTGAAGTC".to_vec();
    for _ in 0..bases.len() {
        let circle = Record::new("r", bases.clone(), None).unwrap();
        let mapper = Mapper::new(vec![circle], settings, None).unwrap();
        let result = mapper
            .worker(&model)
            .map_pair(&read("CAG"), &read("CTT"), &inward(3, 1), |_, _| 0)
            .unwrap();
        let [first, second] = result.reads;
        assert!(result.pairs.is_empty());
        assert_eq!(first.outcome, Outcome::WorkLimitReached);
        assert_eq!(first.best_score, None);
        assert!(first.stats.cells <= settings.max_cells);
        assert!(!first.stats.rescue_attempted);
        assert_eq!(second.placements.len(), 2);
        bases.rotate_left(1);
    }
}

#[test]
fn completed_rescue_reports_scores_below_the_cutoff() {
    let mapper = Mapper::new(vec![read("ACGCTTGAAGTC")], options(), None).unwrap();
    for min_score in [1, 3, 4] {
        let model = Model { min_score, ..SCORE };
        let result = mapper
            .worker(&model)
            .map_pair(
                &read("ACGC"),
                &read("TCCA"),
                &inward(8, min_score),
                |_, _| 0,
            )
            .unwrap();
        let mate = &result.reads[1];
        assert!(mate.stats.rescue_attempted);
        assert_eq!(mate.best_score, Some(3));
        if min_score <= 3 {
            assert_eq!(result.pairs.len(), 1);
            assert_eq!(mate.placements[0].next_score, Some(1));
        } else {
            assert!(result.pairs.is_empty());
            assert_eq!(mate.outcome, Outcome::BelowThreshold);
        }
    }
}

#[test]
fn rescue_uses_the_anchor_when_exhaustive_fallback_is_too_expensive() {
    let mut bases = b"ACGCTTGAAGTC".to_vec();
    for rotation in 0..bases.len() {
        let mapper = Mapper::new(
            vec![Record::new("r", bases.clone(), None).unwrap()],
            options(),
            None,
        )
        .unwrap();
        let mut worker = mapper.worker(&SCORE);
        for (a, b, missing, orientation) in [
            ("ACGC", "TCA", 1, Orientation::FR),
            ("TCAA", "ACG", 1, Orientation::RF),
            ("TCA", "ACGC", 0, Orientation::RF),
            ("ACG", "TCAA", 0, Orientation::FR),
        ] {
            let result = worker
                .map_pair(&read(a), &read(b), &library(), |_, _| 0)
                .unwrap();
            assert_eq!(result.pairs.len(), 1);
            let pair = &result.pairs[0];
            assert_eq!(pair.score, 14);
            assert_eq!(pair.orientation, orientation);
            assert!(pair.rescued);
            let mate = &result.reads[missing];
            assert_eq!(mate.outcome, Outcome::Accepted);
            assert!(mate.stats.rescue_attempted);
            assert!(!result.reads[1 - missing].stats.rescue_attempted);
            let hit = &mate.placements[0];
            assert!(hit.rescued);
            let start = if hit.strand == Strand::Forward { 0 } else { 5 };
            assert_eq!((hit.start + rotation) % bases.len(), start);
        }
        bases.rotate_left(1);
    }
}

#[test]
fn failed_exhaustive_fallback_leaves_budget_for_rescue() {
    let references = vec![
        Record::new("short", "NNNN", None).unwrap(),
        read("ACGCTTGAAGTC"),
    ];
    let mapper = Mapper::new(references, options(), None).unwrap();
    let result = mapper
        .worker(&SCORE)
        .map_pair(&read("ACGC"), &read("TCA"), &library(), |_, _| 0)
        .unwrap();
    assert!(result.pairs[0].rescued);
    assert_eq!(result.reads[1].stats.cells, 4 * 9);
}

#[test]
fn either_boundary_needs_only_one_pass_per_fragment() {
    let circle = format!("ACGC{}", "A".repeat(996));
    let mapper = Mapper::new(
        vec![read(&circle)],
        Settings {
            k: 4,
            ..Settings::default()
        },
        None,
    )
    .unwrap();
    let mut worker = mapper.worker(&SCORE);
    let left = format!("{}AA", "AAAN".repeat(37));
    let right = format!("{}TT", "TTTN".repeat(37));
    for (a, b, missing) in [("ACGC", right.as_str(), 1), (left.as_str(), "GCGT", 0)] {
        let result = worker
            .map_pair(&read(a), &read(b), &inward(400, 7), |_, _| 0)
            .unwrap();
        assert!(result.pairs[0].rescued);
        assert_eq!(result.reads[missing].stats.cells, 151 * 401);
        assert_eq!(result.reads[missing].best_score, Some(115));
    }
}

#[test]
fn insufficient_budget_discards_all_rescue_scores() {
    let references = ["a", "b"].map(|id| Record::new(id, "ACGCTTGAAGTC", None).unwrap());
    let mapper = Mapper::new(
        references.into(),
        Settings {
            max_cells: 89,
            ..options()
        },
        None,
    )
    .unwrap();
    for min_score in [1, 4] {
        let model = Model { min_score, ..SCORE };
        let result = mapper
            .worker(&model)
            .map_pair(
                &read("ACGC"),
                &read("TCCA"),
                &inward(8, min_score),
                |_, _| 0,
            )
            .unwrap();
        let mate = &result.reads[1];
        assert!(result.pairs.is_empty());
        assert!(mate.stats.work_limit_reached);
        assert_eq!(mate.stats.cells, 0);
        assert_eq!(mate.best_score, None);
        assert_eq!(mate.outcome, Outcome::NoSeedMatch);
    }
}

#[test]
fn over_budget_rescue_skips_the_entire_interval() {
    let mapper = Mapper::new(vec![read("ACGCTTGAAGTC")], options(), None).unwrap();
    let lib = Library {
        max_length: 25,
        ..library()
    };
    let result = mapper
        .worker(&SCORE)
        .map_pair(&read("ACGC"), &read("TCA"), &lib, |_, _| 0)
        .unwrap();
    assert!(result.pairs.is_empty());
    assert_eq!(result.reads[0].outcome, Outcome::Accepted);
    let mate = &result.reads[1];
    assert!(mate.stats.rescue_attempted && mate.stats.work_limit_reached);
    assert_eq!(mate.stats.cells, 0);
    assert!(mate.placements.is_empty());
}

#[test]
fn pair_limits_apply_to_the_whole_group_after_filtering_endpoints() {
    let mut lib = inward(8, 7);
    lib.orientations.push(Orientation::FR);
    for (checks, pairs, limit) in [
        (12, 12, None),
        (11, 12, Some(WorkLimit::PairChecks)),
        (12, 11, Some(WorkLimit::Pairs)),
    ] {
        let refs = ["a", "b"].map(|id| Record::new(id, "AAAAAA", None).unwrap());
        let mapper = Mapper::new(
            refs.into(),
            Settings {
                max_pair_checks: checks,
                max_pairs: pairs,
                ..options()
            },
            None,
        )
        .unwrap();
        let result = mapper
            .worker(&SCORE)
            .map_pair(&read("AAAA"), &read("TTTT"), &lib, |_, _| 0)
            .unwrap();
        for mate in &result.reads {
            assert_eq!(mate.stats.limits_reached, limit.as_slice());
            assert_eq!(mate.stats.work_limit_reached, limit.is_some());
            assert_eq!(mate.placements.len(), 12);
        }
        assert_eq!(result.pairs.len(), if limit.is_some() { 0 } else { 12 });
        for pair in result.pairs {
            let first = &result.reads[0].placements[pair.first];
            let second = &result.reads[1].placements[pair.second];
            assert_eq!(first.reference, second.reference);
            assert_eq!(second.start, (first.start + 4) % 6);
            assert!(pair.tied);
        }
    }
}

#[test]
fn rescue_and_pairing_share_one_comparison_budget_at_every_origin() {
    let model = Model {
        min_score: 3,
        ..SCORE
    };
    let mut bases = b"ACGCTTGAAGTC".to_vec();
    for rotation in 0..bases.len() {
        for max_pair_checks in [1, 2] {
            let mapper = Mapper::new(
                vec![Record::new("r", bases.clone(), None).unwrap()],
                Settings {
                    max_pair_checks,
                    ..options()
                },
                None,
            )
            .unwrap();
            let result = mapper
                .worker(&model)
                .map_pair(&read("ACGC"), &read("TCCA"), &inward(8, 3), |_, _| 0)
                .unwrap();
            let mate = &result.reads[1];
            assert_eq!((mate.placements[0].start + rotation) % bases.len(), 4);
            assert!(mate.placements[0].rescued);
            if max_pair_checks == 1 {
                assert!(result.pairs.is_empty());
                assert_eq!(mate.stats.limits_reached, [WorkLimit::PairChecks]);
            } else {
                assert_eq!(result.pairs[0].score, 11);
                assert!(!mate.stats.work_limit_reached);
            }
        }
        bases.rotate_left(1);
    }
}

#[test]
fn a_better_pair_supersedes_an_oversized_tie_across_revolutions() {
    let mapper = Mapper::new(
        vec![read("ACGCTTGAAGTC")],
        Settings {
            max_pairs: 1,
            max_pair_checks: 3,
            ..options()
        },
        None,
    )
    .unwrap();
    let mut worker = mapper.worker(&SCORE);
    let (a, b) = (read("ACGC"), read("TCAA"));
    let mut lib = Library {
        max_length: 32,
        ..inward(8, 8)
    };
    let result = worker
        .map_pair(&a, &b, &lib, |d, _| i64::from(d == 32))
        .unwrap();
    assert_eq!(result.pairs.len(), 1);
    assert_eq!(result.pairs[0].fragment_length, 32);
    assert!(!result.pairs[0].tied);
    assert!(result.reads.iter().all(|r| !r.stats.work_limit_reached));

    lib.max_length = usize::MAX;
    let result = worker
        .map_pair(&a, &b, &lib, |_, _| panic!("over budget"))
        .unwrap();
    assert!(result.pairs.is_empty());
    assert_eq!(
        result.reads[0].stats.limits_reached,
        [WorkLimit::PairChecks]
    );
}

#[test]
fn directed_length_and_bonus_agree_in_both_modes() {
    for exhaustive in [true, false] {
        let mapper = Mapper::new(
            vec![read("CTTGAAGTCACG")],
            Settings {
                exhaustive,
                max_cells: 10_000,
                ..options()
            },
            None,
        )
        .unwrap();
        let mut worker = mapper.worker(&SCORE);
        let lib = Library {
            min_length: 1,
            max_length: 20,
            min_mate_score: 8,
            ..library()
        };
        let (a, b) = (read("ACGC"), read("TCAA"));
        let tied = worker.map_pair(&a, &b, &lib, |_, _| 0).unwrap();
        assert_eq!(
            tied.pairs
                .iter()
                .map(|p| p.fragment_length)
                .collect::<Vec<_>>(),
            [8, 20]
        );
        assert!(tied.pairs.iter().all(|p| p.tied && p.score == 16));
        let best = worker
            .map_pair(&a, &b, &lib, |d, _| if d == 20 { 4 } else { 0 })
            .unwrap();
        assert_eq!(best.pairs.len(), 1);
        assert_eq!(
            (best.pairs[0].score, best.pairs[0].fragment_length),
            (20, 20)
        );
        let failed = worker
            .map_pair(
                &a,
                &b,
                &Library {
                    min_pair_score: 17,
                    ..lib
                },
                |_, _| 0,
            )
            .unwrap();
        assert!(failed.pairs.is_empty());
        assert!(failed.reads.iter().all(|r| r.outcome == Outcome::Accepted));
    }
}

#[test]
fn pair_can_prefer_an_individually_lower_scoring_hit() {
    let mapper = Mapper::new(
        vec![read("ACGCTTGAAGTCACGATTGA")],
        Settings {
            exhaustive: true,
            ..Settings::default()
        },
        None,
    )
    .unwrap();
    let lib = Library {
        min_mate_score: 3,
        min_pair_score: 10,
        ..library()
    };
    let result = mapper
        .worker(&SCORE)
        .map_pair(&read("ACGC"), &read("TCAA"), &lib, |_, _| 0)
        .unwrap();
    assert_eq!(result.pairs[0].score, 16);
    let lib = Library {
        min_length: 9,
        max_length: 9,
        ..lib
    };
    let result = mapper
        .worker(&SCORE)
        .map_pair(&read("ACGC"), &read("TCAA"), &lib, |_, _| 0)
        .unwrap();
    assert!(!result.pairs.is_empty());
    assert!(
        result
            .reads
            .iter()
            .any(|r| r.placements.iter().any(|p| p.rank > 1))
    );
}
