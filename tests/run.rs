//! The program on small synthetic files: every way to read a file gives the same result, and the
//! result is the one the data were made with.
mod common;
use common::*;
use serde_json::Value;

/// the result without the fields that name the input file
fn result(path: &str) -> Value {
    let mut v = json(path);
    v["result"].as_object_mut().unwrap().remove("datei");
    v
}

fn finding<'a>(report: &'a Value, id: &str) -> &'a Value {
    report["findings"].as_array().unwrap().iter().find(|f| f["id"] == id).unwrap_or_else(|| panic!("{id} missing"))
}

#[test]
fn every_way_of_reading_gives_the_same_result() {
    let d = Dir::new("ways");
    let bam_path = d.path("a.bam");
    bam(&bam_path, "SAMPLE", &founder(1, 3), None, 8, 7);
    let cov = ["--by", "5000000", "--thresholds", "1,5", "--per-base", "--mosdepth"];
    let go = |name: &str, threads: &str, env: &[(&str, &str)]| {
        let out = d.path(name);
        let mut args = vec!["qc", "--bam", &bam_path, "--out", &out, "--threads", threads];
        args.extend(cov);
        ok(&run_env(&args, env));
    };
    go("t4", "4", &[]);
    let log = std::fs::read_to_string(d.path("t4.log.jsonl")).unwrap();
    assert!(log.contains("\"parts\":5") || log.contains("\"parts\":6"), "read in parts: {log}");
    go("t1", "1", &[]);
    go("seq", "3", &[("QC_WGS_PARTS", "0")]);
    // without an index the file is read from start to end, and the log says so
    std::fs::remove_file(format!("{bam_path}.bai")).unwrap();
    go("noindex", "4", &[]);
    assert!(std::fs::read_to_string(d.path("noindex.log.jsonl")).unwrap().contains("no index next to the file"));
    // an index of another file is noticed
    let other = d.path("other.bam");
    bam(&other, "OTHER", &founder(2, 3), None, 3, 9);
    std::fs::copy(format!("{other}.bai"), format!("{bam_path}.bai")).unwrap();
    go("stale", "4", &[]);
    let want = result(&d.path("t4.json"));
    let ends = ["mosdepth.global.dist.txt", "mosdepth.summary.txt", "mosdepth.region.dist.txt", "regions.bed.gz", "thresholds.bed.gz", "per-base.bed.gz"];
    for n in ["t1", "seq", "noindex", "stale"] {
        assert_eq!(result(&d.path(&format!("{n}.json"))), want, "{n}");
        for e in ends {
            // the packed files may be cut into blocks differently, so compare what they hold
            let text = |n: &str| {
                let b = std::fs::read(d.path(&format!("{n}.{e}"))).unwrap();
                if !e.ends_with(".gz") {
                    return b;
                }
                let mut o = Vec::new();
                std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&b[..]), &mut o).unwrap();
                o
            };
            assert!(text(n) == text("t4"), "{n} {e}");
        }
    }
    let r = json(&d.path("t4.report.json"));
    assert_eq!(r["schema"], "genome.report.v1");
    assert_eq!(r["head"]["sample"], "SAMPLE");
    for id in ["coverage", "mapped", "duplicates", "sex", "foreign-dna", "ancestry"] {
        finding(&r, id);
    }
    assert!(!exists(&d.path("t4.json.part")));
}

#[test]
fn a_cram_counts_like_its_bam() {
    let d = Dir::new("cram");
    let cram = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/chr20.cram");
    // the same records as BAM
    let mut r = gc_io::cram::MtReader::open(cram, None, 2, None).unwrap();
    let head = r.header().clone();
    let path = d.path("a.bam");
    let mut w = gc_io::bam::Writer::create(&path, &head, 1).unwrap();
    while let Some((b, _)) = r.next_batch().unwrap() {
        let mut at = 0;
        while at < b.len() {
            let n = u32::from_le_bytes(b[at..at + 4].try_into().unwrap()) as usize;
            w.write_record(&b[at + 4..at + 4 + n]).unwrap();
            at += 4 + n;
        }
    }
    w.finish().unwrap();
    ok(&run(&["qc", "--cram", cram, "--out", &d.path("c"), "--threads", "3"]));
    ok(&run(&["qc", "--bam", &path, "--out", &d.path("b"), "--threads", "3"]));
    assert_eq!(result(&d.path("c.json")), result(&d.path("b.json")));
    assert_eq!(json(&d.path("c.json"))["result"]["saetze"]["gesamt"], 400);
}

#[test]
fn foreign_dna_is_found() {
    let d = Dir::new("mix");
    let (a, b) = (founder(11, 3), founder(12, 3));
    for (name, share) in [("pure", 0.0), ("mixed", 0.10)] {
        let p = d.path(&format!("{name}.bam"));
        bam(&p, name, &a, Some((&b, share)), 30, 5);
        ok(&run(&["qc", "--bam", &p, "--out", &d.path(name)]));
        let v = json(&d.path(&format!("{name}.json")));
        let got = v["result"]["fingerabdruck"]["verunreinigung"]["anteil"].as_f64().unwrap();
        assert!((got - share).abs() < 0.015, "{name}: {got} instead of {share}");
        let r = json(&d.path(&format!("{name}.report.json")));
        assert_eq!(r["quality"]["items"].as_array().unwrap().iter().find(|q| q["id"] == "foreign").unwrap()["ok"], share == 0.0);
    }
}

#[test]
fn relatives_are_recognised() {
    let d = Dir::new("relate");
    let (a, b) = (founder(21, 3), founder(22, 3));
    let (c, e) = (child(&a, &b, 23), child(&a, &b, 24));
    let mut args = vec!["relate".to_string()];
    for (n, h, seed) in [("father", &a, 1), ("mother", &b, 2), ("child1", &c, 3), ("child2", &e, 4), ("again", &a, 5)] {
        let p = d.path(&format!("{n}.bam"));
        bam(&p, n, h, None, 25, seed);
        ok(&run(&["qc", "--bam", &p, "--out", &d.path(n)]));
        args.push(d.path(&format!("{n}.json")));
    }
    args.extend(["--out".into(), d.path("fam")]);
    ok(&run(&args.iter().map(|s| s.as_str()).collect::<Vec<_>>()));
    let v = json(&d.path("fam.relate.json"));
    let rel = |x: &str, y: &str| {
        let p = v["result"]["pairs"].as_array().unwrap().iter().find(|p| p["a"] == x && p["b"] == y).unwrap().clone();
        p["relation"].as_str().unwrap().to_string()
    };
    assert_eq!(rel("father", "again"), "same");
    assert_eq!(rel("father", "mother"), "unrelated");
    assert_eq!(rel("father", "child1"), "parent-child");
    assert_eq!(rel("mother", "child2"), "parent-child");
    assert_eq!(rel("child1", "child2"), "siblings");
    assert_eq!(std::fs::read_to_string(d.path("fam.relate.tsv")).unwrap().lines().count(), 11);
}

#[test]
fn fastq_and_report_again() {
    let d = Dir::new("fastq");
    let mut r = Rng(5);
    let mut text = [String::new(), String::new()];
    for i in 0..3000 {
        for t in &mut text {
            let seq: String = (0..80).map(|_| b"ACGT"[(r.next() >> 33) as usize & 3] as char).collect();
            *t += &format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(80));
        }
    }
    let (p1, p2) = (d.path("r1.fq"), d.path("r2.fq"));
    std::fs::write(&p1, &text[0]).unwrap();
    std::fs::write(&p2, &text[1]).unwrap();
    for t in ["1", "4"] {
        ok(&run(&["qc", "--fastq", &p1, "--fastq2", &p2, "--out", &d.path(t), "--threads", t]));
    }
    assert_eq!(json(&d.path("1.json")), json(&d.path("4.json")));
    finding(&json(&d.path("1.report.json")), "read-quality");
    // files of different length do not belong together
    let half: String = text[1].lines().take(4000).map(|l| format!("{l}\n")).collect();
    std::fs::write(&p2, half).unwrap();
    let o = run(&["qc", "--fastq", &p1, "--fastq2", &p2, "--out", &d.path("x")]);
    assert!(String::from_utf8_lossy(&o.stderr).contains("QC-E016"));

    // the report and the page again from the result, without the reads
    let b = d.path("a.bam");
    bam(&b, "S", &founder(1, 3), None, 3, 7);
    ok(&run(&["qc", "--bam", &b, "--out", &d.path("a")]));
    ok(&run(&["report", "--from", &d.path("a.json"), "--out", &d.path("again")]));
    let (x, y) = (json(&d.path("a.report.json")), json(&d.path("again.report.json")));
    for k in ["findings", "results", "quality", "meaning", "limits", "messages"] {
        assert_eq!(x[k], y[k], "{k}");
    }
    assert_eq!(std::fs::read(d.path("a.html")).unwrap(), std::fs::read(d.path("again.html")).unwrap());
}

#[test]
fn the_checksum_of_the_report_holds() {
    let d = Dir::new("crc");
    let b = d.path("a.bam");
    bam(&b, "S", &founder(1, 3), None, 3, 7);
    ok(&run(&["qc", "--bam", &b, "--out", &d.path("a")]));
    let mut r = json(&d.path("a.report.json"));
    let sum = r.as_object_mut().unwrap().remove("checksum").unwrap();
    assert_eq!(sum["value"], qc_wgs::report::crc(serde_json::to_string(&r).unwrap().as_bytes()));
    assert_eq!(r["head"]["result"]["crc32"], qc_wgs::report::crc(&std::fs::read(d.path("a.json")).unwrap()));
}
