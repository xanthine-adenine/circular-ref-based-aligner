mod input;

use std::collections::HashSet;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{Context, Result, bail, ensure};
use circular_ref_based_aligner::{
    Library, Mapper, Model, Orientation, PairPlacement, ReadResult, Settings, Worker,
};
use clap::{ArgGroup, Parser};
use input::{Dataset, Item};
use rayon::prelude::*;
use serde::Serialize;

#[derive(Parser)]
#[command(
    version,
    about = "Align short reads to circular references and write JSON Lines"
)]
#[command(group(ArgGroup::new("datasets").required(true).multiple(true).args(["single", "paired", "interleaved"])))]
struct Args {
    #[arg(short, long, value_name = "FASTA")]
    reference: String,
    #[arg(long, value_names = ["ID", "READS"], num_args = 2)]
    single: Vec<String>,
    #[arg(long, value_names = ["ID", "R1", "R2"], num_args = 3)]
    paired: Vec<String>,
    #[arg(long, value_names = ["ID", "READS"], num_args = 2)]
    interleaved: Vec<String>,
    #[arg(
        long,
        help = "Read or rebuild a persistent seed index",
        conflicts_with = "exhaustive"
    )]
    index: Option<PathBuf>,
    #[arg(
        long,
        help = "Score every start, strand and permitted span without seeds"
    )]
    exhaustive: bool,
    #[arg(short = 'k', long, default_value_t = Settings::default().k)]
    seed_length: usize,
    #[arg(long, default_value_t = Settings::default().radius)]
    radius: usize,
    #[arg(long, default_value_t = Settings::default().candidates, help = "Top candidate count, retaining all cutoff ties")]
    candidates: usize,
    #[arg(long, default_value_t = Settings::default().band)]
    band: usize,
    #[arg(long, default_value_t = Settings::default().max_band)]
    max_band: usize,
    #[arg(
        long,
        help = "Reference bases consumed per placement [default: one revolution]"
    )]
    max_span: Option<usize>,
    #[arg(long, help = "Skip seeds with more than this many occurrences")]
    max_frequency: Option<usize>,
    #[arg(long, default_value_t = Settings::default().max_occurrences, help = "Maximum retrieved seed occurrences per read after frequency filtering")]
    max_occurrences: usize,
    #[arg(long, default_value_t = Settings::default().max_cells, help = "Scoring cell budget per read, including rescue")]
    max_cells: usize,
    #[arg(long, default_value_t = Settings::default().max_trace_cells, help = "Separate cell budget per read for CIGAR traceback")]
    max_trace_cells: usize,
    #[arg(long, default_value_t = Settings::default().max_pair_checks, requires = "fragment", help = "Budget for mate comparisons, extra fragment lengths and rescue boundaries per input pair")]
    max_pair_checks: usize,
    #[arg(long, default_value_t = Settings::default().max_pairs, requires = "fragment", help = "Maximum tied winners per input pair, reported together or omitted together")]
    max_pairs: usize,

    #[arg(
        long,
        default_value_t = 2,
        allow_negative_numbers = true,
        help_heading = "Scoring"
    )]
    match_score: i64,
    #[arg(long, default_value_t = -3, allow_negative_numbers = true, help_heading = "Scoring")]
    mismatch_score: i64,
    #[arg(long, default_value_t = 5, help_heading = "Scoring")]
    gap_open: i64,
    #[arg(long, default_value_t = 1, help_heading = "Scoring")]
    gap_extend: i64,
    #[arg(
        long,
        default_value_t = 1,
        allow_negative_numbers = true,
        help_heading = "Scoring"
    )]
    min_score: i64,

    #[arg(long, value_names = ["MIN", "MAX"], num_args = 2, help = "Enable joint pair scoring for this inclusive length range", help_heading = "Library")]
    fragment: Vec<usize>,
    #[arg(long, value_delimiter = ',', requires = "fragment", value_parser = orientation, help = "Comma-separated FR, RF, FF or RR [default: FR,RF]", help_heading = "Library")]
    orientations: Vec<Orientation>,
    #[arg(
        long,
        allow_negative_numbers = true,
        requires = "fragment",
        help_heading = "Library"
    )]
    min_mate_score: Option<i64>,
    #[arg(
        long,
        allow_negative_numbers = true,
        requires = "fragment",
        help_heading = "Library"
    )]
    min_pair_score: Option<i64>,
    #[arg(
        long,
        allow_negative_numbers = true,
        requires = "fragment",
        help_heading = "Library"
    )]
    rescue_score: Option<i64>,

    #[arg(
        long,
        default_value_t = 0,
        help = "Worker count, zero selects available parallelism"
    )]
    threads: usize,
    #[arg(long, default_value_t = 64, help = "Maximum reads or pairs in flight")]
    batch_size: usize,
}

fn orientation(name: &str) -> Result<Orientation, String> {
    match name {
        "FR" => Ok(Orientation::FR),
        "RF" => Ok(Orientation::RF),
        "FF" => Ok(Orientation::FF),
        "RR" => Ok(Orientation::RR),
        _ => Err(format!("unknown orientation {name}")),
    }
}

impl Args {
    fn datasets(&self) -> Result<Vec<Dataset>> {
        let mut datasets = Vec::new();
        let mut ids = HashSet::new();
        let mut stdin_count = usize::from(self.reference == "-");
        for (files, width, interleaved) in [
            (&self.single, 2, false),
            (&self.paired, 3, false),
            (&self.interleaved, 2, true),
        ] {
            for fields in files.chunks_exact(width) {
                let id = &fields[0];
                ensure!(
                    !id.is_empty() && ids.insert(id),
                    "empty or duplicate dataset ID {id}"
                );
                stdin_count += fields[1..].iter().filter(|s| *s == "-").count();
                datasets.push(Dataset {
                    id: id.clone(),
                    first: fields[1].clone(),
                    second: fields.get(2).cloned(),
                    interleaved,
                });
            }
        }
        ensure!(
            stdin_count <= 1,
            "standard input can be used for only one stream"
        );
        Ok(datasets)
    }

    fn library(&self) -> Result<Option<Library>> {
        if self.fragment.is_empty() {
            return Ok(None);
        }
        let mate = self.min_mate_score.unwrap_or(self.min_score);
        let library = Library {
            orientations: if self.orientations.is_empty() {
                vec![Orientation::FR, Orientation::RF]
            } else {
                self.orientations.clone()
            },
            min_length: self.fragment[0],
            max_length: self.fragment[1],
            min_mate_score: mate,
            min_pair_score: match self.min_pair_score {
                Some(score) => score,
                None => mate
                    .checked_mul(2)
                    .context("default pair threshold overflow")?,
            },
            rescue_score: self.rescue_score.unwrap_or(mate),
        };
        library.validate()?;
        Ok(Some(library))
    }
}

#[derive(Serialize)]
struct Group<'a> {
    r#type: &'static str,
    dataset: &'a str,
    ordinal: usize,
    pair_id: Option<&'a str>,
    reads: Vec<ReadResult>,
    pairs: Vec<PairPlacement>,
}

fn map_item<'a>(
    worker: &mut Worker<'_, Model>,
    dataset: &'a str,
    item: &'a Item,
    library: Option<&Library>,
) -> Result<Group<'a>> {
    let (reads, pairs) = match (&item.second, library) {
        (Some(second), Some(library)) => {
            let result = worker.map_pair(&item.first, second, library, |_, _| 0)?;
            (result.reads.into(), result.pairs)
        }
        (Some(second), None) => {
            let mut a = worker.map(&item.first)?;
            let mut b = worker.map(second)?;
            a.mate = Some(1);
            b.mate = Some(2);
            (vec![a, b], vec![])
        }
        (None, _) => (vec![worker.map(&item.first)?], vec![]),
    };
    Ok(Group {
        r#type: "result",
        dataset,
        ordinal: item.ordinal,
        pair_id: item.pair_id.as_deref(),
        reads,
        pairs,
    })
}

fn write_json(output: &mut impl Write, value: &impl Serialize) -> Result<()> {
    serde_json::to_writer(&mut *output, value)?;
    output.write_all(b"\n")?;
    Ok(())
}

fn write_batch(
    batch: &[Item],
    dataset: &str,
    mapper: &Mapper,
    model: &Model,
    library: Option<&Library>,
    output: &mut impl Write,
) -> Result<()> {
    const BUFFERED_PLACEMENTS: usize = 4096;
    let mut groups = Vec::from_iter(batch.iter().map(|_| OnceLock::new()));
    let mut written = 0;
    while written < batch.len() {
        // Claim consecutive records so even a worker that stops after one large
        // group leaves a complete prefix ready to write in input order.
        let next = AtomicUsize::new(written);
        let workers = rayon::current_num_threads().min(batch.len() - written);
        (0..workers).into_par_iter().for_each(|_| {
            let mut worker = mapper.worker(model);
            let mut buffered = 0;
            while buffered < BUFFERED_PLACEMENTS {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let Some(item) = batch.get(i) else { break };
                let group = groups[i].get_or_init(|| {
                    map_item(&mut worker, dataset, item, library)
                        .with_context(|| format!("record {}", item.ordinal))
                });
                let Ok(group) = group else { break };
                buffered += group.pairs.capacity()
                    + group
                        .reads
                        .iter()
                        .map(|r| r.placements.capacity())
                        .sum::<usize>();
            }
        });
        let end = next.into_inner().min(batch.len());
        for slot in &mut groups[written..end] {
            write_json(output, &slot.take().unwrap()?)?;
        }
        written = end;
    }
    Ok(())
}

fn process(
    dataset: &Dataset,
    mapper: &Mapper,
    model: &Model,
    library: Option<&Library>,
    batch_size: usize,
    output: &mut impl Write,
) -> Result<()> {
    let mut input = dataset.open()?;
    let mut ordinal = 1;
    let mut batch = Vec::new();
    loop {
        batch.clear();
        let mut input_error = None;
        while batch.len() < batch_size {
            match input.next(ordinal) {
                Ok(Some(item)) => batch.push(item),
                Ok(None) => break,
                Err(err) => {
                    input_error = Some(err.context(format!("record {ordinal}")));
                    break;
                }
            }
            ordinal += 1;
        }
        write_batch(&batch, &dataset.id, mapper, model, library, output)?;
        if let Some(err) = input_error {
            return Err(err);
        }
        if batch.len() < batch_size {
            break;
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let args = Args::parse();
    ensure!(args.batch_size > 0, "batch size must be positive");
    ensure!(
        args.gap_open > 0 && args.gap_extend > 0,
        "gap costs must be positive"
    );
    let datasets = args.datasets()?;
    let library = args.library()?;
    let model = Model {
        match_score: args.match_score,
        mismatch_score: args.mismatch_score,
        gap_open: args.gap_open,
        gap_extend: args.gap_extend,
        min_score: args.min_score,
    };
    let settings = Settings {
        exhaustive: args.exhaustive,
        k: args.seed_length,
        radius: args.radius,
        candidates: args.candidates,
        band: args.band,
        max_band: args.max_band,
        max_span: args.max_span,
        max_frequency: args.max_frequency,
        max_occurrences: args.max_occurrences,
        max_cells: args.max_cells,
        max_trace_cells: args.max_trace_cells,
        max_pair_checks: args.max_pair_checks,
        max_pairs: args.max_pairs,
    };
    let mapper = Mapper::new(
        input::references(&args.reference)?,
        settings,
        args.index.as_deref(),
    )?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()?;
    let mut output = BufWriter::new(io::stdout().lock());
    write_json(
        &mut output,
        &serde_json::json!({
            "type": "run", "version": env!("CARGO_PKG_VERSION"), "reference": args.reference,
            "reference_sha256": mapper.digest(), "index_sha256": mapper.index_digest(),
            "model_id": "exact-acgt-affine-v1", "model": model,
            "settings": settings, "library": library, "datasets": datasets,
            "threads": rayon::current_num_threads(), "batch_size": args.batch_size,
        }),
    )?;
    let mut failed = false;
    for dataset in &datasets {
        if let Err(err) = process(
            dataset,
            &mapper,
            &model,
            library.as_ref(),
            args.batch_size,
            &mut output,
        ) {
            if err
                .downcast_ref::<serde_json::Error>()
                .is_some_and(|e| e.is_io())
            {
                return Err(err);
            }
            eprintln!("dataset {}: {err:#}", dataset.id);
            failed = true;
        }
        output.flush()?;
    }
    if failed {
        bail!("one or more datasets failed");
    }
    Ok(())
}
