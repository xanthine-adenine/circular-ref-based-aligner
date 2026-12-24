# circular-ref-based-aligner

Align complete short reads to either strand of circular reference sequences. A placement can cross the FASTA origin. Circularity is a modeling assumption, and a crossing alone cannot establish physical closure or replication.

## Quick start

Build with stable Rust supporting edition 2024. This example maps a read that starts two bases before the end of a circle.

```sh
cargo build --release --locked
printf '>circle\nACGCTTGAAGTC\n' > reference.fa
printf '>origin\nTCACGC\n' > reads.fa
target/release/circular-ref-based-aligner -r reference.fa \
    --single demo reads.fa -k 4 --min-score 12
```

The forward placement has start 10, span 6, CIGAR `6M` and score 12. Use `--help` for all options.

## Inputs

Supply a FASTA reference and one or more named datasets. Repeat options to share the reference index across datasets.

```sh
target/release/circular-ref-based-aligner -r reference.fa --index reference.idx \
    --single singletons singletons.fq \
    --paired sample_a r1.fq r2.fq \
    --interleaved sample_b pairs.fq \
    --fragment 150 400 --orientations FR,RF \
    --min-score 100 --threads 4 --batch-size 64 > results.jsonl
```

- Reads may be plain FASTA or Phred+33 FASTQ, including multiline records. Use `-` for one input stream. IDs are the first whitespace-delimited tokens.
- Paired records must have matching names. The parser checks optional `/1` and `/2` suffixes and mate numbers in Illumina headers. After a mismatch, premature end or malformed record, the program reports the dataset and one-based record number, stops that dataset, continues the others and exits with failure.
- Sequences must be nonempty. Bases are uppercased and U becomes T. IUPAC ambiguity is preserved. Reference IDs must be unique, and distinct IDs can share a sequence.
- An optional `--index` cache records the format version, base encoding, seed length and digest of normalized references in input order. Changing scores reuses it. A stale or damaged recognized index is rebuilt.

## Search and scoring

The default search votes with exact, unambiguous 11-base seeds on both strands. Every circular reference start is indexed once when its seed is unambiguous. A radius of 2 groups nearby votes, counting each read offset once. The mapper tracks the starts and boundaries of covered intervals, so repeated hits at the same candidate share storage. The top 8 candidate starts and all cutoff ties advance to verification. A seed can be excluded with `--max-frequency`.

Verification uses affine gaps with free reference ends. The initial band half-width is 4 and widens to at most 16 when an optimal path touches the edge. Require `radius <= band <= max-band`. The default reference span limit is one revolution per reference. Set `--max-span` to an absolute number of reference bases to allow more or less.

The built-in model scores exact A/C/G/T matches +2 and all other substitutions −3. A gap of length `n` costs `5 + (n - 1)`. The default single-read minimum score is 1. **These settings are provisional.** Set the threshold for the read lengths and model in use.

`--exhaustive` skips the index and scores every strand, start and attainable nonempty span. Use it on small inputs to check sensitivity. Reads shorter than the seed length or without an unambiguous seed also try exhaustive search. A valid seed with no matching occurrence has a separate outcome.

## Pairs

Without `--fragment`, mates are reported independently under one pair ID. With an inclusive length range, the mapper scores compatible placements on the same reference, including overlapping reads and lengths longer than one revolution. The two orientation letters describe the strands of mates 1 and 2. For FR and FF the directed interval runs from mate 1's start to mate 2's exclusive end. For RF and RR it runs from mate 2's start to mate 1's exclusive end. FR and RF are enabled by default.

The CLI adds the mate scores with a zero fragment bonus. The default mate minimum is the single-read minimum. The joint minimum defaults to twice the mate minimum and the rescue threshold defaults to the mate minimum. All highest-scoring qualifying pairs survive. Otherwise each read uses its single-read threshold.

If there is no compatible placement, an eligible anchor can trigger one seed-free search of its mate's allowed intervals. An interrupted seeded search makes that mate ineligible for rescue because the order of tied candidates can affect its remaining budget. An unseedable mate can still be rescued if exhaustive fallback was too expensive to start. The mapper checks that all rescue intervals fit the remaining budget before scoring any of them. If they exceed it, the mapper flags the work limit and keeps the original search results.

## Work limits

Each budget takes a positive integer. The run header records all five. When a budget prevents a complete result, check `stats.work_limit_reached` and `stats.limits_reached`, including on accepted reads.

| Option | Default | Work counted | Limit reported |
| --- | ---: | --- | --- |
| `--max-occurrences` | 10,000,000 | Seed occurrences per read across both strands after frequency filtering | `occurrences` |
| `--max-cells` | 10,000,000 | Scoring cells per read including retries, fallback and rescue | `cells` |
| `--max-trace-cells` | 10,000,000 | Cells to reconstruct all reported CIGARs per read | `trace_cells` |
| `--max-pair-checks` | 10,000,000 | Candidate comparisons, extra fragment lengths and proposed rescue boundaries per input pair | `pair_checks` |
| `--max-pairs` | 100,000 | Winning combinations per input pair, including all tied fragment lengths | `pairs` |

Pair comparisons use only compatible strands and reference IDs, and only ends within the directed fragment range. Each comparison costs one check, plus one for each additional possible length. Rescue charges one check per proposed boundary per anchor and orientation before merging duplicate intervals. Comparisons before and after rescue share this budget.

If the pair budget or the final tie group exceeds its limit, the mapper omits the entire group of pairs and reports the mates independently. The same applies if either mate's selected placements exceed its traceback budget. Both reads carry the limit. If independent traceback also exceeds its budget, that read retains its best score with no placements. Large result groups can cause a batch to be written in several passes, in input order.

## JSON Lines output

The first line describes the run, inputs, normalized reference and index SHA-256 digests, scoring model, search limits and library settings. Each subsequent line groups one read or pair, in input order within its dataset.

- `dataset`, one-based `ordinal`, `pair_id` and the IDs in `reads` identify the source records.
- `placements` use zero-based forward-reference starts on both strands. The unwrapped exclusive end is `start + span`. CIGAR uses `M` for aligned bases, `I` for inserted read bases and `D` for deleted reference bases. Reverse-strand CIGAR follows the reverse-complemented read.
- `rank` is one-based, equal scores share a rank, and `next_score` gives the next lower score when available. Joint selection can retain a lower-ranked placement. Each entry in `pairs` uses zero-based `first` and `second` indices into the respective mate's reported placements.
- `outcome` distinguishes `accepted`, `below_threshold`, `no_seed_match`, `unseedable`, `all_matches_excluded`, `band_limit_reached` and `work_limit_reached`. A `below_threshold` result includes the best score, even when only rescue found a placement. A `band_limit_reached` result means no complete path fit the final bands and span limit together. Check `stats` for excluded seeds, pruned candidates, occurrences, verified windows, band contact, fallback, work limits and rescue.

Scores are raw integers. Seed lookup, pruning and banding can miss an optimum. An unsuccessful search leaves target presence unresolved.

## Rust API and checks

`Mapper::new` constructs an immutable reference set. Each thread can call `mapper.worker(&model)` with a `Scoring` implementation and reuse that worker for `map` and `map_pair`. A `Site` carries the oriented query, read offset, forward reference and wrapped position. Insertions use the reference boundary and deletions use the read boundary. Gap costs are positive. Qualities are numeric Phred values. Models requiring them can override `requires_qualities`. The pair API accepts a function of fragment length and orientation for the joint score bonus.

```sh
cargo test --locked
cargo clippy --all-targets --locked -- -D warnings
```

## Synthetic evaluation

Build the example in release mode. `--count` counts single reads or pairs. The search flags `-k`, `--radius`, `--candidates`, `--band`, `--max-band`, `--max-frequency` and all five work limits have the same defaults as the CLI.

```sh
cargo build --locked --release --example evaluate
target/release/examples/evaluate recall --count 100 -k 11
target/release/examples/evaluate paired-recall --count 100 --panel related --errors clustered
target/release/examples/evaluate paired-recall --count 100 --panel related --fragment 53 53
target/release/examples/evaluate single --count 5000
target/release/examples/evaluate paired --count 250 --panel repeated --fragment 100 2100
```

The deterministic `random` panel uses one circle. The `related` panel adds an identical copy with a distinct ID and a third reference with substitutions every 17 bases. The `repeated` panel repeats one sequence around the circle. Choose `--errors exact`, `mixed` (default) or `clustered`. Mixed reads include exact matches, single substitutions, one-base insertions or deletions and ambiguous bases. Clustered reads include runs of substitutions or ambiguous bases, six-base insertions or deletions and spaced substitutions.

| Modes | Reference length | Read length before edits | Generated fragment | Default library |
| --- | ---: | ---: | ---: | ---: |
| `recall`, `paired-recall` | 61 (62 for repeated) | 24 | 52 | 48–56 |
| `single`, `paired` | 1,000 | 100 | 220 | 200–240 |

Pairs alternate FR and RF. `--fragment MIN MAX` changes the allowed library range while the generated fragment stays fixed. The model uses the CLI substitution and gap defaults with a minimum score equal to the original read length per mate. The joint minimum is twice that value.

The throughput modes time one worker, including read generation and excluding index construction and file I/O. Index time is reported separately. Use `/usr/bin/time -f '%M KiB'` before the command to measure peak resident memory on Linux. Synthetic results alone cannot establish suitable settings for a real dataset.

### Interpreting recall

`recall` measures the fraction of exhaustive positives for which at least one optimal placement survived. The comparison includes reference ID, strand, start, span and score. `paired-recall` requires both placements from the **same** exhaustive pair, including its orientation, length and joint score. Independently accepted mates do not count as a pair. Equivalent CIGARs and rescue provenance do not affect the comparison. The evaluator reports `n/a` if there are no exhaustive positives.

Each missed group gets one diagnostic. The evaluator checks work limits first, then replays missed placements with `Worker::placement_status`. The exhaustive search and each replay use separate 10-million-cell budgets so that experiments with small fast-search budgets still have a baseline. The run fails if the baseline or replay is incomplete.

| Counter | Interpretation |
| --- | --- |
| `work_limit` | The fast search reached a work limit on at least one read in the missed group. |
| `no_seed_match` | No seed voted on the target reference and strand. |
| `frequency_limit` | The target won a window only after restoring excluded seeds and testing all candidates. |
| `candidate_pruning` | A discarded candidate's window recovered the target. |
| `band_limit` | Votes existed, but the retained bands could not realize the target score at its coordinates. |
| `window_selection` | A retained band could realize the score, but another placement scored higher in that window. |
| `pair_selection` | Both placements survived individually and the optimal pair was absent. |

For a pair, the earlier loss of the two mates determines the stage. Across tied optima, the evaluator uses the one that reached the latest stage. These diagnostics help identify which settings to investigate when several limits interact.
