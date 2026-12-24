//! Every wrong input ends with its stable code, on stderr and in the log, and leaves no result.
mod common;
use common::*;

fn fails(d: &Dir, args: &[&str], code: &str, exit: i32) {
    let out = d.path("out");
    let _ = std::fs::remove_file(format!("{out}.log.jsonl"));
    let mut a = args.to_vec();
    a.extend(["--out", &out]);
    let o = run(&a);
    let err = String::from_utf8_lossy(&o.stderr);
    assert_eq!(o.status.code(), Some(exit), "{args:?}: {err}");
    assert!(err.contains(code), "{args:?}: {err}");
    if exit == 1 {
        let log = std::fs::read_to_string(format!("{out}.log.jsonl")).unwrap();
        assert!(log.lines().last().unwrap().contains(&format!("\"code\":\"{code}\"")), "{log}");
        assert!(!exists(&format!("{out}.json")));
    }
}

#[test]
fn wrong_inputs() {
    let d = Dir::new("errors");
    let bam_path = d.path("a.bam");
    bam(&bam_path, "S", &founder(1, 3), None, 3, 7);
    fails(&d, &["qc"], "QC-E001", 2);
    fails(&d, &["qc", "--bam", &bam_path, "--nonsense"], "QC-E001", 2);
    fails(&d, &["qc", "--bam", &bam_path, "--threads", "many"], "QC-E001", 2);
    fails(&d, &["qc", "--bam", &bam_path, "--cram", &bam_path], "QC-E001", 2);
    fails(&d, &["qc", "--bam", &d.path("none.bam")], "QC-E010", 1);
    fails(&d, &["qc", "--bam", &d.0.to_string_lossy()], "QC-E012", 1);
    std::fs::write(d.path("empty.bam"), b"").unwrap();
    fails(&d, &["qc", "--bam", &d.path("empty.bam")], "QC-E011", 1);
    std::fs::write(d.path("text.bam"), b"not a BAM").unwrap();
    fails(&d, &["qc", "--bam", &d.path("text.bam")], "QC-E014", 1);
    fails(&d, &["report", "--from", &d.path("text.bam")], "QC-E021", 1);
    std::fs::write(d.path("a.bed"), "chr1\t5\n").unwrap();
    fails(&d, &["qc", "--bam", &bam_path, "--by", &d.path("a.bed")], "QC-E016", 1);

    // cut off in the middle: never a result
    let all = std::fs::read(&bam_path).unwrap();
    std::fs::write(d.path("cut.bam"), &all[..all.len() / 2]).unwrap();
    fails(&d, &["qc", "--bam", &d.path("cut.bam")], "QC-E014", 1);
    std::fs::copy(format!("{bam_path}.bai"), d.path("cut.bam.bai")).unwrap();
    fails(&d, &["qc", "--bam", &d.path("cut.bam"), "--threads", "4"], "QC-E014", 1);

    // records out of order
    let mut r = gc_io::bam::Reader::open(&bam_path, 1).unwrap();
    let mut w = gc_io::bam::Writer::create(d.path("unsorted.bam"), &r.header, 1).unwrap();
    let (mut recs, mut x) = (Vec::new(), Vec::new());
    while r.read_record(&mut x).unwrap() {
        recs.push(x.clone());
    }
    recs.swap(10, 3000);
    recs.iter().for_each(|x| w.write_record(x).unwrap());
    w.finish().unwrap();
    fails(&d, &["qc", "--bam", &d.path("unsorted.bam")], "QC-E018", 1);
}

#[test]
fn an_unwritable_folder() {
    let d = Dir::new("nowrite");
    let o = run(&["qc", "--fastq", &d.path("x.fq"), "--out", &d.path("missing/out")]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("QC-E020"));
}
