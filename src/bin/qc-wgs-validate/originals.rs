//! The results of qc-wgs next to those of the tools it replaces, on the same file. The tools are
//! run by hand (validation/README.md); this reads what they wrote.
use super::{Res, read};
use serde_json::Value;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::BufRead;
use std::path::Path;

struct Table {
    rows: String,
}

impl Table {
    fn add(&mut self, tool: &str, what: &str, original: f64, own: f64, digits: usize) {
        let _ = writeln!(self.rows, "{tool}\t{what}\t{original:.digits$}\t{own:.digits$}\t{:.digits$}", own - original);
    }
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

/// Rows of a table with a header line, by column name.
fn columns(text: &str) -> Vec<BTreeMap<&str, &str>> {
    let mut lines = text.lines().filter(|l| l.contains('\t'));
    let head: Vec<&str> = lines.next().unwrap_or("").trim_start_matches('#').split('\t').collect();
    lines.map(|l| head.iter().copied().zip(l.split('\t')).collect()).collect()
}

fn field(row: &BTreeMap<&str, &str>, name: &str) -> f64 {
    row.get(name).and_then(|v| v.trim().parse().ok()).unwrap_or(f64::NAN)
}

/// One module of `fastqc_data.txt`: its lines, header lines included.
fn module<'a>(text: &'a str, name: &str) -> Vec<Vec<&'a str>> {
    let from = text.lines().skip_while(|l| !l.strip_prefix(">>").is_some_and(|l| l.starts_with(name)));
    from.skip(1).take_while(|l| !l.starts_with(">>END_MODULE")).map(|l| l.split('\t').collect()).collect()
}

fn parse(s: &str) -> f64 {
    s.parse().unwrap_or(f64::NAN)
}

/// Bases per contig on which two `per-base.bed.gz` differ, and the largest difference in depth.
fn per_base(a: &Path, b: &Path) -> Res<(u64, u64, i64)> {
    type Lines = std::io::Lines<std::io::BufReader<flate2::read::MultiGzDecoder<std::fs::File>>>;
    let open = |p: &Path| -> Res<Lines> {
        let f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
        Ok(std::io::BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f)).lines())
    };
    let next = |l: &mut Lines| -> Res<Option<(String, u64, u64, i64)>> {
        let Some(l) = l.next() else { return Ok(None) };
        let l = l.map_err(|e| e.to_string())?;
        let c: Vec<&str> = l.split('\t').collect();
        let [name, s, e, d] = c[..] else { return Err(format!("not a per-base line: {l}")) };
        let int = |x: &str| x.parse::<u64>().map_err(|e| format!("{l}: {e}"));
        Ok(Some((name.to_string(), int(s)?, int(e)?, int(d)? as i64)))
    };
    let (mut fa, mut fb) = (open(a)?, open(b)?);
    let (mut x, mut y) = (next(&mut fa)?, next(&mut fb)?);
    let (mut total, mut different, mut largest) = (0, 0, 0);
    while let (Some(p), Some(q)) = (&mut x, &mut y) {
        if p.0 != q.0 || p.1 != q.1 {
            return Err(format!("the files part at {}:{} and {}:{}", p.0, p.1, q.0, q.1));
        }
        let end = p.2.min(q.2);
        let n = end - p.1;
        total += n;
        if p.3 != q.3 {
            different += n;
            largest = largest.max((p.3 - q.3).abs());
        }
        (p.1, q.1) = (end, end);
        let (done_p, done_q) = (p.2 == end, q.2 == end);
        if done_p {
            x = next(&mut fa)?;
        }
        if done_q {
            y = next(&mut fb)?;
        }
    }
    if x.is_some() || y.is_some() {
        return Err("one per-base file is longer than the other".into());
    }
    Ok((total, different, largest))
}

pub fn run(dir: &str, out: &str) -> Res<()> {
    let dir = Path::new(dir);
    let v: Value = serde_json::from_str(&read(&dir.join("qc.json"))?).map_err(|e| e.to_string())?;
    let v = &v["result"];
    let mut t = Table { rows: String::from("tool\tmeasure\toriginal\tqc_wgs\tdifference\n") };
    let file = |name: &str| dir.join(name).exists().then(|| read(&dir.join(name))).transpose();

    if let Some(s) = file("flagstat.txt")? {
        let p = &v["saetze"]["bestanden"];
        for (line, key) in [("in total", "gesamt"), ("secondary", "sekundaer"), ("supplementary", "ergaenzend"), ("duplicates", "duplikate"), ("mapped (", "mit_ort"), ("properly paired", "richtiges_paar"), ("singletons", "nur_selbst_mit_ort")] {
            // the line is "N + M words"
            let n = s.lines().find(|l| l.splitn(4, ' ').nth(3).is_some_and(|w| w.starts_with(line))).and_then(|l| l.split(' ').next());
            t.add("samtools flagstat", line.trim_end_matches(" ("), n.map_or(f64::NAN, parse), num(&p[key]), 0);
        }
    }
    // the same again with QC_WGS_OVERLAP=proper, where only the pairs flagged as proper count once
    for (tool, own) in [("mosdepth", "qc"), ("mosdepth, QC_WGS_OVERLAP=proper", "proper")] {
        let (theirs, ours) = (file("mosdepth.mosdepth.summary.txt")?, file(&format!("{own}.mosdepth.summary.txt"))?);
        if let (Some(a), Some(b)) = (&theirs, &ours) {
            let (a, b) = (columns(a), columns(b));
            let total = |r: &[BTreeMap<&str, &str>], c: &str| r.iter().find(|r| r["chrom"] == "total").map_or(f64::NAN, |r| field(r, c));
            t.add(tool, "bases", total(&a, "bases"), total(&b, "bases"), 0);
            t.add(tool, "mean", total(&a, "mean"), total(&b, "mean"), 2);
            let differ = a.iter().filter(|r| !b.contains(r)).count() + b.iter().filter(|r| !a.contains(r)).count();
            t.add(tool, "summary lines that differ", 0.0, differ as f64, 0);
        }
        if let (Some(a), Some(b)) = (file("mosdepth.mosdepth.global.dist.txt")?, file(&format!("{own}.mosdepth.global.dist.txt"))?) {
            let (a, b): (std::collections::HashSet<&str>, std::collections::HashSet<&str>) = (a.lines().collect(), b.lines().collect());
            t.add(tool, "distribution lines that differ", 0.0, a.symmetric_difference(&b).count() as f64, 0);
        }
        let (a, b) = (dir.join("mosdepth.per-base.bed.gz"), dir.join(format!("{own}.per-base.bed.gz")));
        if a.exists() && b.exists() {
            let (total, different, largest) = per_base(&a, &b)?;
            t.add(tool, "positions compared", total as f64, total as f64, 0);
            t.add(tool, "positions with another depth", 0.0, different as f64, 0);
            t.add(tool, "largest difference in depth", 0.0, largest as f64, 0);
        }
    }
    if let Some(s) = file("vb2.selfSM")? {
        let r = columns(&s);
        let r = r.first().ok_or("vb2.selfSM is empty")?;
        t.add("VerifyBamID2", "foreign DNA", field(r, "FREEMIX"), num(&v["fingerabdruck"]["verunreinigung"]["anteil"]), 5);
    }
    if let Some(s) = file("somalier.samples.tsv")? {
        let r = columns(&s);
        let r = r.first().ok_or("somalier.samples.tsv is empty")?;
        let g = v["fingerabdruck"]["genotypen"].as_str().unwrap_or("");
        // Somalier counts the autosomes; the sites of X are at the end of the table
        let auto = qc_wgs::fingerprint::panel_autosomal();
        for (name, c) in [("n_hom_ref", '0'), ("n_het", '1'), ("n_hom_alt", '2')] {
            let own = g.chars().zip(&auto).filter(|(x, a)| **a && *x == c).count();
            t.add("Somalier", name, field(r, name), own as f64, 0);
        }
    }
    if let Some(s) = file("telseq.tsv")? {
        let (mut kb, mut n) = (0.0, 0.0);
        for r in columns(&s) {
            let (l, reads) = (field(&r, "LENGTH_ESTIMATE"), field(&r, "Total"));
            if l.is_finite() && reads.is_finite() {
                (kb, n) = (kb + l * reads, n + reads);
            }
        }
        t.add("TelSeq", "telomere length, kb", kb / n, num(&v["lesequalitaet"]["telomer"]["laenge_kb"]), 3);
    }
    if let Some(s) = file("fastqc_data.txt")? {
        fastqc(&s, &v["lesequalitaet"]["reads"], &mut t);
    }
    print!("{}", t.rows);
    std::fs::write(Path::new(out).join("originals.tsv"), t.rows).map_err(|e| e.to_string())
}

/// FastQC counts both reads of a pair together when it reads a BAM; run it with `--nogroup`.
fn fastqc(s: &str, reads: &Value, t: &mut Table) {
    let mates: Vec<&Value> = reads.as_array().into_iter().flatten().collect();
    let n: f64 = mates.iter().map(|m| num(&m["reads"])).sum();
    let basic = module(s, "Basic Statistics");
    let total = basic.iter().find(|r| r[0] == "Total Sequences").map_or(f64::NAN, |r| parse(r[1]));
    t.add("FastQC", "reads", total, n, 0);
    // mean over both mates of a value per cycle, weighted by the reads that reach the cycle
    let cycle = |i: usize, key: &str| {
        let c = mates.iter().map(|m| &m["je_zyklus"][i]).filter(|c| c.is_object());
        let (sum, n) = c.fold((0.0, 0.0), |(s, n), c| (s + num(&c[key]) * num(&c["basen"]), n + num(&c["basen"])));
        sum / n
    };
    let mut largest = |what: &str, digits: usize, pairs: Vec<(f64, f64)>| {
        // the row shows the cycle with the largest difference
        let far = pairs.into_iter().max_by(|a, b| (a.0 - a.1).abs().total_cmp(&(b.0 - b.1).abs()));
        let (a, b) = far.unwrap_or((f64::NAN, f64::NAN));
        t.add("FastQC", what, a, b, digits);
    };
    let rows = |name: &str| module(s, name).into_iter().filter(|r| !r[0].starts_with('#')).enumerate().collect::<Vec<_>>();
    largest("mean quality, cycle with the largest difference", 3, rows("Per base sequence quality").iter().map(|(i, r)| (parse(r[1]), cycle(*i, "q_mittel"))).collect());
    // columns of FastQC: G A T C, in percent
    let content = rows("Per base sequence content");
    let bases = [("g", 1), ("a", 2), ("t", 3), ("c", 4)];
    let acgt = |i: usize| 1.0 - cycle(i, "n");
    largest("bases in %, cycle with the largest difference", 3, content.iter().flat_map(|(i, r)| bases.map(|(b, k)| (parse(r[k]), 100.0 * cycle(*i, b) / acgt(*i)))).collect());
    largest("N in %, cycle with the largest difference", 4, rows("Per base N content").iter().map(|(i, r)| (parse(r[1]), 100.0 * cycle(*i, "n"))).collect());
    largest("reads with GC of n %, share in %, largest difference", 3, rows("Per sequence GC content").iter().map(|(i, r)| {
        let own: f64 = mates.iter().map(|m| num(&m["gc_prozent"][*i])).sum();
        (100.0 * parse(r[1]) / total, 100.0 * own / n)
    }).collect());
    // names in FastQC, and the start of the adapter
    let adapters = [("Illumina Universal", "AGATCGGAAGAG"), ("Small RNA 3'", "TGGAATTCTCGG"), ("Small RNA 5'", "GATCGTCGGACT"), ("Nextera", "CTGTCTCTTATA"), ("PolyA", "AAAAAAAAAAAA"), ("PolyG", "GGGGGGGGGGGG")];
    let m = module(s, "Adapter Content");
    let mut pairs = vec![];
    for (k, name) in m.iter().find(|r| r[0].starts_with('#')).into_iter().flatten().enumerate().skip(1) {
        let Some((_, start)) = adapters.iter().find(|a| name.contains(a.0)) else { continue };
        for (i, r) in m.iter().filter(|r| !r[0].starts_with('#')).enumerate() {
            let own: f64 = mates.iter().flat_map(|m| m["adapter"].as_array().into_iter().flatten().filter(|a| a["anfang"] == *start).map(|a| num(&a["anteil_bis_zyklus"][i]) * num(&m["reads"]))).sum();
            pairs.push((parse(r[k]), 100.0 * own / n));
        }
    }
    largest("reads with adapter in %, cycle and adapter with the largest difference", 4, pairs);
    // FastQC throws both mates into one count, qc-wgs counts each mate on its own
    let left = module(s, "Sequence Duplication Levels").iter().find(|r| r[0].contains("Deduplicated")).map_or(f64::NAN, |r| parse(r[1]));
    let own: f64 = mates.iter().map(|m| num(&m["wiederholungen"]["verbleibend_anteil"]) * num(&m["reads"])).sum();
    t.add("FastQC", "different reads in % (FastQC: both mates together)", left, 100.0 * own / n, 2);
}
