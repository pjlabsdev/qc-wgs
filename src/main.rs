use qc_wgs::fingerprint::{self, PANEL_ID};
use qc_wgs::relate::{self, Genotypes};
use qc_wgs::scan::{self, By, Options, Progress};
use qc_wgs::{errors, facts, html, mcp, mosdepth, report, runlog};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

mod update;

const TOOL: update::Tool = update::Tool { name: "qc-wgs", package: "qc-wgs", repo: "pjlabsdev/qc-wgs", no_update: "QC_WGS_NO_UPDATE", lang: "QC_WGS_LANG", version: env!("CARGO_PKG_VERSION") };

const USAGE: &str = "
  qc-wgs qc --bam FILE.bam | --cram FILE.cram [--ref REF.fa] --out PREFIX [--threads N]
  qc-wgs qc --fastq R1.fq.gz [--fastq2 R2.fq.gz] --out PREFIX [--threads N]
      coverage files as from mosdepth (BAM and CRAM):
      --mosdepth             PREFIX.mosdepth.global.dist.txt and PREFIX.mosdepth.summary.txt
      --by BED|WINDOW        also per region (BED file, or windows of this many bases)
      --thresholds 1,10,20   bases per region with at least these depths
      --per-base             PREFIX.per-base.bed.gz
      --mapq N               coverage per fragment only from reads with at least this MAPQ
      --sample NAME          name in the report (default: from the read group, else PREFIX)
      --trace depth,contigs  details of these subjects in the run log
  qc-wgs report --from RESULT.json --out PREFIX
      report and page again from PREFIX.json, or from the .bamqc.json of genome fq2bam
  qc-wgs relate A.json B.json [...] --out PREFIX
      relatedness of samples from their fingerprints
  qc-wgs diag PREFIX         diagnostic package of a run (log and version, no reads)
  qc-wgs mcp                 MCP server over stdio
  qc-wgs update [--check]    newer release from GitHub into the folder of this program
  qc-wgs --version";

fn usage(why: &str) -> ! {
    eprintln!("qc-wgs {}{USAGE}", env!("CARGO_PKG_VERSION"));
    errors::fail("QC-E001", why)
}

/// The options of a command: `--name value`, `--flag`, and what is left over.
struct Args {
    values: Vec<(String, String)>,
    flags: Vec<String>,
    rest: Vec<String>,
}

impl Args {
    fn parse(args: &[String], with_value: &[&str], flags: &[&str]) -> Self {
        let mut a = Args { values: vec![], flags: vec![], rest: vec![] };
        let mut it = args.iter();
        while let Some(x) = it.next() {
            let (name, inline) = match x.split_once('=') {
                Some((n, v)) if n.starts_with("--") => (n, Some(v.to_string())),
                _ => (x.as_str(), None),
            };
            if with_value.contains(&name) {
                if a.get(name).is_some() {
                    usage(&format!("{name} is given twice"));
                }
                let Some(v) = inline.or_else(|| it.next().cloned()) else { usage(&format!("{name} needs a value")) };
                a.values.push((name.to_string(), v));
            } else if flags.contains(&name) && inline.is_none() {
                a.flags.push(name.to_string());
            } else if name.starts_with("--") {
                usage(&format!("unknown option {name}"));
            } else {
                a.rest.push(x.clone());
            }
        }
        a
    }
    fn get(&self, name: &str) -> Option<&str> {
        self.values.iter().find(|v| v.0 == name).map(|v| v.1.as_str())
    }
    fn has(&self, name: &str) -> bool {
        self.flags.iter().any(|f| f == name)
    }
    fn number<T: std::str::FromStr>(&self, name: &str) -> Option<T> {
        self.get(name).map(|v| v.parse().unwrap_or_else(|_| usage(&format!("{name}: {v} is not a valid number"))))
    }
}

fn need(p: &str) {
    match std::fs::metadata(p) {
        Err(e) => errors::fail("QC-E010", &format!("{p}: {e}")),
        Ok(m) if m.is_dir() => errors::fail("QC-E012", p),
        Ok(m) if m.is_file() && m.len() == 0 => errors::fail("QC-E011", p),
        Ok(_) => {}
    }
}

fn on(name: &str) -> bool {
    std::env::var(name).map_or(true, |v| v != "0")
}

/// Writes under a temporary name first, so that a file with the final name is always complete.
fn write(path: &str, bytes: &[u8]) {
    let part = format!("{path}.part");
    std::fs::write(&part, bytes).and_then(|_| std::fs::rename(&part, path)).unwrap_or_else(|e| errors::fail("QC-E020", &format!("{path}: {e}")));
}

fn pretty(v: &Value) -> Vec<u8> {
    let mut s = serde_json::to_string_pretty(v).unwrap_or_default();
    s.push('\n');
    s.into_bytes()
}

fn base(p: &str) -> String {
    Path::new(p).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
}

/// German system language, or as set with QC_WGS_LANG
fn german() -> bool {
    std::env::var("QC_WGS_LANG").or_else(|_| std::env::var("LC_ALL")).or_else(|_| std::env::var("LANG")).unwrap_or_default().starts_with("de")
}

fn commit() -> &'static str {
    option_env!("QC_WGS_COMMIT").unwrap_or("unknown")
}

fn start_log(out: &str) {
    if let Err(e) = runlog::start(out) {
        errors::fail("QC-E020", &format!("{out}.log.jsonl: {e}"));
    }
}

/// `PREFIX.report.json` and `PREFIX.html` from the facts file.
fn write_report(facts: &Value, json_name: &str, bytes: &[u8], out: &str, sample: &str, inputs: Value, runtime: Option<f64>) {
    let origin = report::Origin { sample, file: json_name, bytes, inputs, commit: commit(), runtime };
    let part = report::build(facts, &origin);
    for q in part["quality"]["items"].as_array().into_iter().flatten() {
        let id = q["id"].as_str().unwrap_or("");
        let en = part["messages"]["en"].as_str().unwrap_or("");
        runlog::decision("report", id, if q["ok"] == false { "outside the limit" } else { "within the limit" }, &format!("{} ({})", q["value"], report::resolve(en, &q["requirement"], false)), q.clone());
    }
    write(&format!("{out}.report.json"), &pretty(&part));
    write(&format!("{out}.html"), html::page(facts, &part, german()).as_bytes());
}

fn sample_name(facts: &Value, given: Option<&str>, out: &str) -> String {
    let from_header = facts["kopf"]["lesegruppen"].as_array().and_then(|g| g.iter().find_map(|r| r["SM"].as_str())).filter(|s| !s.is_empty());
    given.or(from_header).map(|s| s.to_string()).unwrap_or_else(|| base(out))
}

/// Signs of life every few seconds while `f` runs: in the log, and on stderr.
fn watched<T>(step: &str, progress: &Arc<Progress>, f: impl FnOnce() -> T) -> T {
    let stop = Arc::new(AtomicBool::new(false));
    let handle = {
        let (stop, progress, step) = (stop.clone(), progress.clone(), step.to_string());
        let since = runlog::secs();
        std::thread::spawn(move || {
            let mut tick = 0u32;
            while !stop.load(Ordering::Relaxed) {
                std::thread::park_timeout(std::time::Duration::from_secs(1));
                tick += 1;
                if stop.load(Ordering::Relaxed) || !tick.is_multiple_of(10) {
                    continue;
                }
                let mb = |x: &std::sync::atomic::AtomicU64| (x.load(Ordering::Relaxed) >> 20) as usize;
                let (done, total) = (mb(&progress.done), mb(&progress.total));
                runlog::progress(&step, done, total, since);
                if total > 0 {
                    eprintln!("[{step}] {done} of {total} MB, {:.0} s", runlog::secs() - since);
                } else {
                    eprintln!("[{step}] {:.0} s", runlog::secs() - since);
                }
            }
        })
    };
    let r = f();
    stop.store(true, Ordering::Relaxed);
    handle.thread().unpark();
    let _ = handle.join();
    r
}

fn qc(args: &[String]) {
    let a = Args::parse(
        args,
        &["--bam", "--cram", "--fastq", "--fastq2", "--ref", "--out", "--threads", "--by", "--thresholds", "--mapq", "--sample", "--trace"],
        &["--mosdepth", "--per-base"],
    );
    if let Some(x) = a.rest.first() {
        usage(&format!("unexpected argument {x}"));
    }
    let inputs: Vec<(&str, &str)> = ["--bam", "--cram", "--fastq"].iter().filter_map(|n| a.get(n).map(|v| (*n, v))).collect();
    let [(kind, input)] = inputs[..] else { usage("give exactly one of --bam, --cram and --fastq") };
    let Some(out) = a.get("--out") else { usage("--out PREFIX is missing") };
    let fastq = kind == "--fastq";
    if !fastq && a.get("--fastq2").is_some() {
        usage("--fastq2 needs --fastq");
    }
    let depth_files = a.has("--mosdepth") || a.has("--per-base") || a.get("--by").is_some();
    if fastq && (depth_files || a.get("--thresholds").is_some() || a.get("--mapq").is_some()) {
        usage("a FASTQ has no coverage: --mosdepth, --by, --thresholds, --per-base and --mapq need --bam or --cram");
    }
    if a.get("--thresholds").is_some() && a.get("--by").is_none() {
        usage("--thresholds needs --by");
    }
    let threads: usize = a.number("--threads").unwrap_or_else(|| std::thread::available_parallelism().map_or(4, |n| n.get()));
    if threads == 0 {
        usage("--threads must be at least 1");
    }
    let mut thresholds: Vec<u32> = a.get("--thresholds").map(|t| t.split(',').map(|x| x.trim().parse().unwrap_or_else(|_| usage(&format!("--thresholds: {x} is not a number")))).collect()).unwrap_or_default();
    thresholds.sort_unstable();
    thresholds.dedup();
    let by = a.get("--by").map(|b| match b.parse::<u64>() {
        Ok(0) => usage("--by: a window needs at least one base"),
        Ok(n) => By::Window(n),
        Err(_) => By::Bed(PathBuf::from(b)),
    });
    let opt = Options {
        threads,
        reference: a.get("--ref").map(PathBuf::from),
        by,
        thresholds,
        per_base: a.has("--per-base"),
        min_mapq: a.number("--mapq").unwrap_or(0),
        parts: on("QC_WGS_PARTS"),
        read_quality: on("QC_WGS_READ_QUALITY"),
        fingerprint: on("QC_WGS_FINGERPRINT"),
    };

    update::on_start(&TOOL);
    start_log(out);
    let trace = a.get("--trace").map(|s| s.to_string()).or_else(|| std::env::var("QC_WGS_TRACE").ok()).unwrap_or_default();
    runlog::set_trace(trace.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect());
    let mut files = vec![input];
    files.extend(a.get("--fastq2"));
    files.extend(a.get("--ref"));
    if let Some(By::Bed(_)) = opt.by {
        files.extend(a.get("--by"));
    }
    files.iter().for_each(|f| need(f));
    let command: Vec<String> = std::env::args().collect();
    let infos: Vec<Value> = files.iter().map(|f| runlog::file_info(f)).collect();
    runlog::header(
        &format!("qc {}", &kind[2..]),
        &command,
        json!({"threads": threads, "by": a.get("--by").map(base), "thresholds": opt.thresholds, "per_base": opt.per_base, "mosdepth_files": depth_files, "min_mapq": opt.min_mapq, "parts": opt.parts, "read_quality": opt.read_quality, "fingerprint": opt.fingerprint, "trace": trace}),
        infos.clone(),
        json!({"site_table": PANEL_ID}),
    );
    let progress = Arc::new(Progress::default());
    let sample_of = |facts: &Value| sample_name(facts, a.get("--sample"), out);
    let json_path = format!("{out}.json");
    let mut outputs: Vec<String> = Vec::new();

    let step = runlog::begin("count");
    let facts = if fastq {
        let paths: Vec<PathBuf> = std::iter::once(input).chain(a.get("--fastq2")).map(PathBuf::from).collect();
        let r = watched("count", &progress, || scan::fastq(&paths, &opt, &progress)).unwrap_or_else(|(c, m)| errors::fail(c, &m));
        let facts = facts::fastq_facts(&paths, &r);
        step.end(json!({"bases": facts["qualitaet"]["basen"]}));
        facts
    } else {
        let path = Path::new(input);
        let s = watched("count", &progress, || if kind == "--bam" { scan::bam(path, &opt, &progress) } else { scan::cram(path, &opt, &progress) }).unwrap_or_else(|(c, m)| errors::fail(c, &m));
        let f = &s.qc.flags;
        step.end(json!({"records": f.passed.total + f.failed.total, "passed": f.passed.total, "failed_vendor_check": f.failed.total, "duplicates": f.passed.duplicates, "parts": s.parts}));
        if let Some(why) = &s.note {
            runlog::decision("count", "parts", "read from start to end", why, json!({"parts": 1}));
        }
        runlog::decision("count", "assembly", s.build.map_or("unknown", |b| b.name()), "from names and lengths of the contigs in the header", json!({"contigs": s.qc.contigs.len()}));
        let step = runlog::begin("evaluate");
        let facts = facts::facts(path, &s.header_text, &s.qc, Some(&s.depth), s.build, &[]);
        let sex = &facts["abdeckung"]["geschlecht"];
        runlog::decision("evaluate", "sex", sex["deutung"].as_str().unwrap_or("?"), "from the usual coverage (per 100 kb) of X and Y relative to the autosomes", sex.clone());
        if let Some(v) = facts["fingerabdruck"].as_object() {
            runlog::decision("evaluate", "foreign_dna", &v["verunreinigung"]["anteil"].to_string(), "share with the highest likelihood at the common SNVs", v["verunreinigung"].clone());
        }
        for c in facts["abdeckung"]["contigs"].as_array().into_iter().flatten().filter(|_| runlog::traced("contigs")) {
            runlog::trace("contigs", c["name"].as_str().unwrap_or(""), c.clone());
        }
        runlog::trace("depth", "autosomes", facts["abdeckung"]["autosomen"].clone());
        runlog::trace("depth", "fragments", facts["abdeckung"]["fragmente"].clone());
        step.end(json!({}));
        if depth_files {
            let step = runlog::begin("coverage files");
            let names: Vec<String> = s.qc.contigs.iter().map(|c| c.name.clone()).collect();
            let made = mosdepth::write(out, &names, &s.depth, threads).unwrap_or_else(|e| errors::fail("QC-E020", &format!("{out}: {e}")));
            step.end(json!({"files": made.len()}));
            outputs.extend(made.iter().map(|m| format!("{}.{m}", base(out))));
        }
        facts
    };
    let step = runlog::begin("write");
    let bytes = pretty(&facts::envelope(&facts));
    write(&json_path, &bytes);
    // report and page come from the file as written, so that `qc-wgs report` gives the same bytes
    let facts = serde_json::from_slice(&bytes).ok().and_then(|v| facts::from_envelope(&v)).unwrap_or(facts);
    let sample = sample_of(&facts);
    write_report(&facts, &base(&json_path), &bytes, out, &sample, json!(infos), Some(runlog::secs()));
    step.end(json!({"files": 3}));
    finish(out, outputs, &["json", "report.json", "html"]);
    summary(&format!("{out}.report.json"));
}

fn finish(out: &str, mut outputs: Vec<String>, ends: &[&str]) {
    outputs.extend(ends.iter().chain(&["log.jsonl", "log.txt"]).map(|e| format!("{}.{e}", base(out))));
    runlog::finish(true, outputs);
}

/// The key findings on stdout.
fn summary(report_json: &str) {
    let Ok(part) = std::fs::read_to_string(report_json).map_err(|_| ()).and_then(|t| serde_json::from_str::<Value>(&t).map_err(|_| ())) else { return };
    let m = part["messages"][if german() { "de" } else { "en" }].as_str().unwrap_or("");
    for f in part["findings"].as_array().into_iter().flatten() {
        println!("{}", report::resolve(m, &f["text"], german()));
    }
}

fn read_facts(p: &str) -> (Value, Vec<u8>) {
    need(p);
    let bytes = std::fs::read(p).unwrap_or_else(|e| errors::fail("QC-E021", &format!("{p}: {e}")));
    let v: Value = serde_json::from_slice(&bytes).unwrap_or_else(|e| errors::fail("QC-E021", &format!("{p}: {e}")));
    let Some(f) = facts::from_envelope(&v) else { errors::fail("QC-E021", &format!("{p}: schema {} instead of {}", v["schema"], facts::SCHEMA)) };
    (f, bytes)
}

fn report_again(args: &[String]) {
    let a = Args::parse(args, &["--from", "--out", "--sample"], &[]);
    let (Some(from), Some(out), None) = (a.get("--from"), a.get("--out"), a.rest.first()) else { usage("report needs --from RESULT.json and --out PREFIX") };
    let log = format!("{out}.log.jsonl");
    if Path::new(&log).exists() {
        // the log of the run that made the result stays as it is
        eprintln!("[report] {log} exists and is kept");
    } else {
        start_log(out);
    }
    runlog::header("report", &std::env::args().collect::<Vec<_>>(), json!({}), vec![runlog::file_info(from)], json!({}));
    let (facts, bytes) = read_facts(from);
    let sample = sample_name(&facts, a.get("--sample"), out);
    let inputs = facts["datei"]["bam"].as_str().map(|b| json!([{"name": base(b), "bytes": facts["datei"]["bam_bytes"]}])).unwrap_or(json!([]));
    write_report(&facts, &base(from), &bytes, out, &sample, inputs, None);
    finish(out, vec![], &["report.json", "html"]);
    summary(&format!("{out}.report.json"));
}

fn relate_samples(args: &[String]) {
    let a = Args::parse(args, &["--out"], &[]);
    let Some(out) = a.get("--out") else { usage("--out PREFIX is missing") };
    if a.rest.len() < 2 {
        usage("relate needs the PREFIX.json of at least two samples");
    }
    start_log(out);
    runlog::header("relate", &std::env::args().collect::<Vec<_>>(), json!({"min_sites": relate::MIN_SITES}), a.rest.iter().map(|p| runlog::file_info(p)).collect(), json!({"site_table": PANEL_ID}));
    let step = runlog::begin("read");
    let autosomal = fingerprint::panel_autosomal();
    let samples: Vec<(String, Genotypes, Value, f64)> = a
        .rest
        .iter()
        .map(|p| {
            let (f, _) = read_facts(p);
            let fp = &f["fingerabdruck"];
            let (Some(gt), Some(table)) = (fp["genotypen"].as_str(), fp["tafel"].as_str()) else { errors::fail("QC-E022", &format!("{p}: no fingerprint of this version")) };
            if table != PANEL_ID || gt.len() != autosomal.len() {
                errors::fail("QC-E022", &format!("{p}: site table {table} instead of {PANEL_ID}"));
            }
            let name = sample_name(&f, None, p.trim_end_matches(".json").trim_end_matches(".bamqc"));
            let v = &fp["verunreinigung"];
            // if the reads cannot tell whether the foreign DNA is a relative's, the higher share counts
            let relative = if v["verwandte"]["deutung"] == "ausgeschlossen" { 0.0 } else { v["verwandte"]["anteil"].as_f64().unwrap_or(0.0) };
            let foreign = v["anteil"].as_f64().unwrap_or(0.0).max(relative);
            (name, Genotypes::parse(gt, |i| autosomal[i]), f["abdeckung"]["geschlecht"]["deutung"].clone(), foreign)
        })
        .collect();
    step.end(json!({"samples": samples.len()}));
    let step = runlog::begin("compare");
    let mut tsv = String::from("sample_a\tsample_b\trelatedness\trelation\tsites\tibs0\tibs2\tshared_hets\thets_a\thets_b\n");
    let mut pairs = Vec::new();
    let check_foreign = std::env::var("QC_WGS_RELATE_FOREIGN").map_or(true, |v| v != "0");
    for (i, (na, x, _, fa)) in samples.iter().enumerate() {
        for (nb, y, _, fb) in &samples[i + 1..] {
            let mut p = relate::compare(x, y);
            let foreign = if check_foreign { fa.max(*fb) } else { 0.0 };
            p.relation = relate::with_foreign(p.relation, foreign);
            tsv += &format!("{na}\t{nb}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", p.relatedness, p.relation.key(), p.sites, p.ibs0, p.ibs2, p.shared_hets, p.hets_a, p.hets_b);
            let v = json!({"a": na, "b": nb, "relatedness": (p.relatedness * 1e4).round() / 1e4, "relation": p.relation.key(), "sites": p.sites, "ibs0": p.ibs0, "ibs2": p.ibs2, "shared_hets": p.shared_hets, "hets_a": p.hets_a, "hets_b": p.hets_b});
            runlog::decision("compare", &format!("{na} {nb}"), p.relation.key(), &format!("relatedness {:.3} from {} sites, {} with opposite homozygotes, up to {:.1} % foreign DNA", p.relatedness, p.sites, p.ibs0, 100.0 * fa.max(*fb)), v.clone());
            println!("{na}\t{nb}\t{:.3}\t{}", p.relatedness, p.relation.key());
            pairs.push(v);
        }
    }
    step.end(json!({"pairs": pairs.len()}));
    let doc = json!({"schema": "genome.relate.v1", "tool": "qc-wgs", "version": env!("CARGO_PKG_VERSION"), "result": {
        "site_table": PANEL_ID,
        "samples": samples.iter().map(|(n, g, sex, foreign)| json!({"name": n, "sites_called": g.called, "hets": g.hets, "sex": sex, "foreign": foreign})).collect::<Vec<_>>(),
        "pairs": pairs,
    }});
    write(&format!("{out}.relate.tsv"), tsv.as_bytes());
    write(&format!("{out}.relate.json"), &pretty(&doc));
    finish(out, vec![], &["relate.tsv", "relate.json"]);
}

fn main() {
    errors::install_panic_hook();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let rest = args.get(1..).unwrap_or(&[]);
    let help = |x: &String| matches!(x.as_str(), "--help" | "-h");
    match args.first().map(|s| s.as_str()) {
        Some(_) if rest.iter().any(help) => println!("qc-wgs {}{USAGE}", env!("CARGO_PKG_VERSION")),
        Some("--version" | "-V") => println!("qc-wgs {} ({})", env!("CARGO_PKG_VERSION"), commit()),
        Some("--help" | "-h" | "help") => println!("qc-wgs {}{USAGE}", env!("CARGO_PKG_VERSION")),
        Some("qc") => qc(rest),
        Some("report") => report_again(rest),
        Some("relate") => relate_samples(rest),
        Some("diag") => runlog::diag(rest),
        Some("mcp") => mcp::run(),
        Some("update") => update::run(&TOOL, rest),
        Some(x) => usage(&format!("unknown command {x}")),
        None => usage("no command"),
    }
}
