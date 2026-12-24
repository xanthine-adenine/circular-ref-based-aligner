mod evaluation;

use std::time::Instant;

use anyhow::{Result, ensure};
use circular_ref_based_aligner::{
    Library, Mapper, Model, Orientation, Outcome, ReadResult, Record, Settings, Strand,
};
use clap::{Parser, ValueEnum};
use evaluation::Recall;

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Mode {
    Single,
    Paired,
    Recall,
    PairedRecall,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Panel {
    Random,
    Related,
    Repeated,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Errors {
    Mixed,
    Clustered,
    Exact,
}

#[derive(Parser)]
#[command(about = "Measure single-worker throughput or recall on deterministic synthetic inputs")]
struct Args {
    mode: Mode,
    #[arg(long, default_value_t = 1000, help = "Number of reads or pairs")]
    count: usize,
    #[arg(long, value_enum, default_value_t = Panel::Random)]
    panel: Panel,
    #[arg(long, value_enum, default_value_t = Errors::Mixed)]
    errors: Errors,
    #[arg(long, value_names = ["MIN", "MAX"], num_args = 2)]
    fragment: Vec<usize>,
    #[arg(short = 'k', long, default_value_t = Settings::default().k)]
    seed_length: usize,
    #[arg(long, default_value_t = Settings::default().radius)]
    radius: usize,
    #[arg(long, default_value_t = Settings::default().candidates)]
    candidates: usize,
    #[arg(long, default_value_t = Settings::default().band)]
    band: usize,
    #[arg(long, default_value_t = Settings::default().max_band)]
    max_band: usize,
    #[arg(long)]
    max_frequency: Option<usize>,
    #[arg(long, default_value_t = Settings::default().max_occurrences)]
    max_occurrences: usize,
    #[arg(long, default_value_t = Settings::default().max_cells)]
    max_cells: usize,
    #[arg(long, default_value_t = Settings::default().max_trace_cells)]
    max_trace_cells: usize,
    #[arg(long, default_value_t = Settings::default().max_pair_checks)]
    max_pair_checks: usize,
    #[arg(long, default_value_t = Settings::default().max_pairs)]
    max_pairs: usize,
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

fn change(base: &mut u8) {
    *base = if *base == b'A' { b'C' } else { b'A' };
}

fn references(panel: Panel, small: bool) -> Result<Vec<Record>> {
    let bases = match (panel, small) {
        (Panel::Repeated, true) => circle(31).repeat(2),
        (Panel::Repeated, false) => circle(100).repeat(10),
        (_, true) => circle(61),
        (_, false) => circle(1000),
    };
    let mut records = vec![Record::new("circle", bases, None)?];
    if matches!(panel, Panel::Related) {
        let mut sibling = records[0].bases().to_vec();
        records.push(Record::new("copy", sibling.clone(), None)?);
        for base in sibling.iter_mut().skip(7).step_by(17) {
            change(base);
        }
        records.push(Record::new("sibling", sibling, None)?);
    }
    Ok(records)
}

fn read(
    bases: &[u8],
    start: usize,
    length: usize,
    reverse: bool,
    errors: Errors,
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
    match (errors, variant % 5) {
        (Errors::Mixed, 1) => change(&mut seq[mid]),
        (Errors::Mixed, 2) => seq.insert(mid, b'C'),
        (Errors::Mixed, 3) => {
            seq.remove(mid);
        }
        (Errors::Mixed, 4) => {
            seq[mid / 2] = b'N';
            seq[mid + mid / 2] = b'N';
        }
        (Errors::Clustered, 0) => seq[mid - 2..mid + 2].iter_mut().for_each(change),
        (Errors::Clustered, 1) => {
            seq.splice(mid..mid, *b"AGCTGA");
        }
        (Errors::Clustered, 2) => {
            seq.drain(mid..mid + 6);
        }
        (Errors::Clustered, 3) => seq[mid - 2..mid + 2].fill(b'N'),
        (Errors::Clustered, 4) => {
            change(&mut seq[mid - 3]);
            change(&mut seq[mid + 3]);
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

#[derive(Default)]
struct Totals {
    reads: usize,
    accepted: usize,
    occurrences: usize,
    windows: usize,
    cells: usize,
    work_limits: usize,
    rescued_pairs: usize,
}

impl Totals {
    fn add(&mut self, read: &ReadResult) {
        self.reads += 1;
        self.occurrences += read.stats.occurrences;
        self.windows += read.stats.windows;
        self.cells += read.stats.cells;
        self.work_limits += usize::from(read.stats.work_limit_reached);
    }
}

fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(args.count > 0, "count must be positive");
    let recall = matches!(args.mode, Mode::Recall | Mode::PairedRecall);
    let paired = matches!(args.mode, Mode::Paired | Mode::PairedRecall);
    ensure!(
        paired || args.fragment.is_empty(),
        "--fragment requires a paired mode"
    );
    let (length, fragment, tolerance) = if recall { (24, 52, 4) } else { (100, 220, 20) };
    let refs = references(args.panel, recall)?;
    let model = Model {
        match_score: 2,
        mismatch_score: -3,
        gap_open: 5,
        gap_extend: 1,
        min_score: length as i64,
    };
    let settings = Settings {
        k: args.seed_length,
        candidates: args.candidates,
        radius: args.radius,
        band: args.band,
        max_band: args.max_band,
        max_frequency: args.max_frequency,
        max_occurrences: args.max_occurrences,
        max_cells: args.max_cells,
        max_trace_cells: args.max_trace_cells,
        max_pair_checks: args.max_pair_checks,
        max_pairs: args.max_pairs,
        ..Settings::default()
    };
    let start = Instant::now();
    let mapper = Mapper::new(refs.clone(), settings, None)?;
    let build = start.elapsed();
    let mut worker = mapper.worker(&model);
    let library = Library {
        orientations: vec![Orientation::FR, Orientation::RF],
        min_length: args
            .fragment
            .first()
            .copied()
            .unwrap_or(fragment - tolerance),
        max_length: args
            .fragment
            .last()
            .copied()
            .unwrap_or(fragment + tolerance),
        min_mate_score: model.min_score,
        min_pair_score: 2 * model.min_score,
        rescue_score: model.min_score,
    };
    library.validate()?;
    let oracle = recall
        .then(|| {
            Mapper::new(
                refs.clone(),
                Settings {
                    exhaustive: true,
                    ..Settings::default()
                },
                None,
            )
        })
        .transpose()?;
    let mut oracle_worker = oracle.as_ref().map(|mapper| mapper.worker(&model));
    let mut results = Recall::default();
    let mut totals = Totals::default();
    let start = Instant::now();
    for i in 0..args.count {
        let bases = refs[i % refs.len()].bases();
        let offset = i * 37 % bases.len();
        let first = read(bases, offset, length, !paired && i % 2 == 1, args.errors, i)?;
        if paired {
            let second = read(
                bases,
                offset + fragment - length,
                length,
                true,
                args.errors,
                i + 1,
            )?;
            let [a, b] = if i % 2 == 0 {
                [&first, &second]
            } else {
                [&second, &first]
            };
            let result = worker.map_pair(a, b, &library, |_, _| 0)?;
            totals.accepted += usize::from(!result.pairs.is_empty());
            totals.rescued_pairs += usize::from(result.pairs.iter().any(|p| p.rescued));
            for mate in &result.reads {
                totals.add(mate);
            }
            if let Some(oracle) = &mut oracle_worker {
                let exact = oracle.map_pair(a, b, &library, |_, _| 0)?;
                results.paired(&mut worker, [a, b], &result, &exact)?;
            }
        } else {
            let result = worker.map(&first)?;
            totals.add(&result);
            totals.accepted += usize::from(result.outcome == Outcome::Accepted);
            if let Some(oracle) = &mut oracle_worker {
                let exact = oracle.map(&first)?;
                results.single(&mut worker, &first, &result, &exact)?;
            }
        }
    }
    let elapsed = start.elapsed().as_secs_f64();
    println!(
        "mode={:?} panel={:?} errors={:?} k={} radius={} candidates={} band={} max_band={} max_frequency={:?} max_occurrences={} max_cells={} max_trace_cells={} max_pair_checks={} max_pairs={} index_build={build:?}",
        args.mode,
        args.panel,
        args.errors,
        settings.k,
        settings.radius,
        settings.candidates,
        settings.band,
        settings.max_band,
        settings.max_frequency,
        settings.max_occurrences,
        settings.max_cells,
        settings.max_trace_cells,
        settings.max_pair_checks,
        settings.max_pairs
    );
    if paired {
        println!(
            "fragment={}..={} rescued_pairs={}",
            library.min_length, library.max_length, totals.rescued_pairs
        );
    }
    println!(
        "reads={} accepted_groups={} occurrences={} windows={} cells={} work_limited_reads={}",
        totals.reads,
        totals.accepted,
        totals.occurrences,
        totals.windows,
        totals.cells,
        totals.work_limits
    );
    if recall {
        results.print();
    } else {
        println!("reads_per_second={:.0}", totals.reads as f64 / elapsed);
    }
    Ok(())
}
