use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

struct Fixture(PathBuf);

impl Fixture {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("circular-aligner-{}-{name}", std::process::id()));
        fs::create_dir(&path).unwrap();
        let fixture = Self(path);
        fixture.write("ref.fa", ">r\nACGCTTGAAGTC\n");
        fixture
    }

    fn write(&self, name: &str, contents: &str) {
        fs::write(self.0.join(name), contents).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_circular-ref-based-aligner"))
            .current_dir(&self.0)
            .args(["--reference", "ref.fa"])
            .args(args)
            .output()
            .unwrap()
    }

    fn results(&self, args: &[&str]) -> Vec<Value> {
        let output = self.run(args);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        lines(&output)
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn lines(output: &Output) -> Vec<Value> {
    String::from_utf8_lossy(&output.stdout)
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}

#[test]
fn no_path_inside_the_band_is_distinct_from_a_rejected_score() {
    let fixture = Fixture::new("no-path");
    fixture.write("read.fa", ">read\nACGC\n");
    let mut args = vec![
        "--single",
        "sample",
        "read.fa",
        "-k",
        "4",
        "--max-span",
        "1",
        "--radius",
        "0",
        "--band",
        "1",
        "--max-band",
        "1",
        "--min-score",
        "-100",
    ];
    let banded = fixture.results(&args);
    let read = &banded[1]["reads"][0];
    assert_eq!(read["outcome"], "band_limit_reached");
    assert!(read["best_score"].is_null());
    assert_eq!(read["stats"]["band_edge"], true);
    args.push("--exhaustive");
    let exhaustive = fixture.results(&args);
    assert_eq!(exhaustive[1]["reads"][0]["best_score"], -5);
}

#[test]
fn ordered_batches_independent_of_dataset_order_or_worker_count() {
    let fixture = Fixture::new("order");
    fixture.write("a.fa", ">r1\nACGC\n>r2\nCTTG\n>r3\nTTGA\n>r4\nCTTA\n");
    fixture.write("b.fq", "@r5\nTCAA\n+\nIIII\n");
    let a = fixture.results(&[
        "-k",
        "4",
        "--threads",
        "1",
        "--batch-size",
        "1",
        "--single",
        "a",
        "a.fa",
        "--single",
        "b",
        "b.fq",
    ]);
    let b = fixture.results(&[
        "-k",
        "4",
        "--threads",
        "3",
        "--batch-size",
        "3",
        "--single",
        "b",
        "b.fq",
        "--single",
        "a",
        "a.fa",
    ]);
    assert_eq!(a.len(), 6);
    assert_eq!(a[0]["type"], "run");
    assert_eq!(a[1..5], b[2..]);
    assert_eq!(a[5], b[1]);
    for (i, group) in a[1..5].iter().enumerate() {
        assert_eq!(group["ordinal"], i + 1);
        assert_eq!(group["reads"][0]["read_id"], format!("r{}", i + 1));
    }
}

#[test]
fn separate_and_interleaved_mates_agree_and_missing_library_is_independent() {
    let fixture = Fixture::new("pairs");
    let first = "@p/1\nACGC\n+\nIIII\n";
    let second = "@p/2\nTCAA\n+\nIIII\n";
    fixture.write("a.fq", first);
    fixture.write("b.fq", second);
    fixture.write("both.fq", &format!("{first}{second}"));
    let a = fixture.results(&[
        "--paired",
        "sample",
        "a.fq",
        "b.fq",
        "-k",
        "4",
        "--fragment",
        "8",
        "8",
        "--orientations",
        "FR",
    ]);
    let b = fixture.results(&[
        "--interleaved",
        "sample",
        "both.fq",
        "-k",
        "4",
        "--fragment",
        "8",
        "8",
    ]);
    assert_eq!(a[1], b[1]);
    assert_eq!(a[1]["pairs"][0]["score"], 16);
    let c = fixture.results(&["--interleaved", "sample", "both.fq", "-k", "4"]);
    assert_eq!(c[1]["pair_id"], "p");
    assert_eq!(c[1]["reads"][1]["mate"], 2);
    assert!(c[1]["pairs"].as_array().unwrap().is_empty());
}

#[test]
fn bad_dataset_stops_at_first_error_and_following_datasets_continue() {
    let fixture = Fixture::new("bad-pairs");
    fixture.write("a.fa", ">a/1\nACGC\n>b/1\nACGC\n");
    fixture.write("b.fa", ">a/2\nTCAA\n>other/2\nTCAA\n");
    fixture.write("truncated.fa", ">p/1\nA\n");
    fixture.write("ok.fa", ">solo/1\nACGC\n>solo/2\nTCAA\n");
    let out = fixture.run(&[
        "--paired",
        "first",
        "a.fa",
        "b.fa",
        "--interleaved",
        "second",
        "truncated.fa",
        "--interleaved",
        "last",
        "ok.fa",
    ]);
    assert!(!out.status.success());
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(error.contains("dataset first: record 2: mate IDs differ"));
    assert!(error.contains("dataset second: record 1: missing interleaved mate"));
    let records = lines(&out);
    assert!(
        records
            .iter()
            .any(|v| v["dataset"] == "first" && v["ordinal"] == 1)
    );
    assert_eq!(records.len(), 3);
    assert_eq!(records[2]["dataset"], "last");
}

#[test]
fn index_reuse_rebuild_and_protection_of_non_index_files() {
    let fixture = Fixture::new("index");
    fixture.write("reads.fa", ">r\nACGC\n");
    let args = [
        "--single",
        "a",
        "reads.fa",
        "--index",
        "index",
        "-k",
        "4",
        "--match-score",
        "2",
    ];
    let file = fixture.0.join("index");
    let a = fixture.results(&args);
    let initial = fs::read(&file).unwrap();
    let mut changed = args;
    changed[8] = "4";
    fixture.write("ref.fa", ">r desc\nacgcuugaaguc\n");
    let b = fixture.results(&changed);
    assert_eq!(initial, fs::read(&file).unwrap());
    assert_eq!(a[0]["reference_sha256"], b[0]["reference_sha256"]);
    assert_eq!(a[0]["index_sha256"], b[0]["index_sha256"]);
    assert_eq!(b[1]["reads"][0]["best_score"], 16);

    let mut corrupt = initial.clone();
    *corrupt.last_mut().unwrap() ^= 1;
    fs::write(&file, corrupt).unwrap();
    assert_eq!(fixture.results(&args)[1], a[1]);
    assert_eq!(initial, fs::read(&file).unwrap());
    changed[6] = "2";
    assert_ne!(
        a[0]["index_sha256"],
        fixture.results(&changed)[0]["index_sha256"]
    );
    assert_ne!(initial, fs::read(&file).unwrap());

    fixture.write("ref.fa", ">z\nCCCCCCCCCCCA\n");
    let c = fixture.results(&args);
    assert_ne!(c[0]["reference_sha256"], b[0]["reference_sha256"]);
    assert_eq!(c[1]["reads"][0]["outcome"], "no_seed_match");
    let mut invalid = args;
    invalid[4] = "reads.fa";
    assert!(!fixture.run(&invalid).status.success());
    assert_eq!(
        fs::read_to_string(fixture.0.join("reads.fa")).unwrap(),
        ">r\nACGC\n"
    );
}
