use std::time::Instant;

use anyhow::{Result, ensure};
use circular_ref_based_aligner::{
    Library, Mapper, Model, Orientation, Outcome, Record, Settings, Strand,
};
use clap::{Parser, ValueEnum};

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Mode {
    Single,
    Paired,
    Recall,
}

#[derive(Parser)]
struct Args {
    mode: Mode,
    #[arg(long, default_value_t = 1000)]
    count: usize,
    #[arg(short = 'k', default_value_t = Settings::default().k)]
    seed_length: usize,
}

fn circle(len: usize) -> Vec<u8> {
    let mut seed = 271828u32;
    (0..len)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(seed >> 30) as usize]
        })
        .collect()
}

fn read(
    bases: &[u8],
    start: usize,
    length: usize,
    reverse: bool,
    variant: usize,
) -> Result<Record> {
    let mut seq: Vec<_> = bases
        .iter()
        .copied()
        .cycle()
        .skip(start % bases.len())
        .take(length)
        .collect();
    let mid = length / 2;
    match variant % 5 {
        1 => seq[mid] = if seq[mid] == b'A' { b'C' } else { b'A' },
        2 => seq.insert(mid, b'C'),
        3 => {
            seq.remove(mid);
        }
        4 => {
            seq[mid / 2] = b'N';
            seq[mid + mid / 2] = b'N';
        }
        _ => {}
    }
    let read = Record::new("synthetic", seq, None)?;
    if !reverse {
        return Ok(read);
    }
    let oriented = read.oriented(Strand::Reverse);
    let bases = (0..read.bases().len())
        .map(|i| oriented.base(i))
        .collect::<Vec<_>>();
    Record::new("synthetic", bases, None)
}

fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(args.count > 0, "count must be positive");
    let recall = matches!(args.mode, Mode::Recall);
    let paired = matches!(args.mode, Mode::Paired);
    let (length, size) = if recall { (24, 61) } else { (100, 1000) };
    let bases = circle(size);
    let reference = Record::new("circle", bases.clone(), None)?;
    let model = Model {
        match_score: 2,
        mismatch_score: -3,
        gap_open: 5,
        gap_extend: 1,
        min_score: length as i64,
    };
    let settings = Settings {
        k: args.seed_length,
        ..Settings::default()
    };
    let start = Instant::now();
    let mapper = Mapper::new(vec![reference.clone()], settings, None)?;
    let build = start.elapsed();
    let mut worker = mapper.worker(&model);
    let library = Library {
        orientations: vec![Orientation::FR],
        min_length: 200,
        max_length: 240,
        min_mate_score: model.min_score,
        min_pair_score: 2 * model.min_score,
        rescue_score: model.min_score,
    };
    let oracle = Mapper::new(
        vec![reference],
        Settings {
            exhaustive: true,
            ..settings
        },
        None,
    )?;
    let mut oracle_worker = oracle.worker(&model);
    let (mut accepted, mut optimal, mut seed_misses) = (0, 0, 0);
    let (mut occurrences, mut windows) = (0, 0);
    let start = Instant::now();
    for i in 0..args.count {
        let offset = i * 37 % size;
        let first = read(&bases, offset, length, !paired && i % 2 == 1, i)?;
        if paired {
            let second = read(&bases, offset + 120, length, true, i + 1)?;
            let result = worker.map_pair(&first, &second, &library, |_, _| 0)?;
            accepted += usize::from(!result.pairs.is_empty());
            for mate in result.reads {
                occurrences += mate.stats.occurrences;
                windows += mate.stats.windows;
            }
        } else {
            let result = worker.map(&first)?;
            occurrences += result.stats.occurrences;
            windows += result.stats.windows;
            if recall {
                let exact = oracle_worker.map(&first)?;
                ensure!(
                    !exact.stats.work_limit_reached,
                    "exhaustive search exceeded its budget"
                );
                if exact.outcome == Outcome::Accepted {
                    accepted += 1;
                    let found = result.placements.iter().any(|hit| {
                        exact
                            .placements
                            .iter()
                            .take_while(|p| p.rank == 1)
                            .any(|p| {
                                (p.score, p.strand, p.start, p.span)
                                    == (hit.score, hit.strand, hit.start, hit.span)
                            })
                    });
                    optimal += usize::from(found);
                    seed_misses += usize::from(!found && result.outcome == Outcome::NoSeedMatch);
                }
            } else {
                accepted += usize::from(result.outcome == Outcome::Accepted);
            }
        }
    }
    let elapsed = start.elapsed().as_secs_f64();
    let reads = if paired { 2 * args.count } else { args.count };
    println!(
        "mode={:?} k={} index_build={build:?} reads={reads} occurrences={occurrences} windows={windows}",
        args.mode, settings.k
    );
    if recall {
        println!(
            "exhaustive_accepted={accepted} optimal_retained={optimal} no_seed_match={seed_misses} other_misses={}",
            accepted - optimal - seed_misses
        );
    } else {
        println!(
            "accepted_groups={accepted} reads_per_second={:.0}",
            reads as f64 / elapsed
        );
    }
    Ok(())
}
