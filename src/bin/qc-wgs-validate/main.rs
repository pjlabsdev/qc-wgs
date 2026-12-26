//! Measures qc-wgs against truth that does not come from the tools it replaces, and writes the
//! numbers of README and report to `validation/results`. See validation/README.md.
use qc_wgs::fingerprint::{Build, Counts, Fingerprint, ancestry, panel_autosomal};
use qc_wgs::relate::{Genotypes, Pair, Relation, compare, with_foreign};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};

mod giab;
mod originals;
mod sex;

type Res<T> = Result<T, String>;

fn read(p: &std::path::Path) -> Res<String> {
    std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))
}

/// Runs `f` for 0..n on all cores and returns the results in order.
fn parallel<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let mut all: Vec<(usize, T)> = std::thread::scope(|s| {
        let h: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let mut v = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= n {
                            return v;
                        }
                        v.push((i, f(i)));
                    }
                })
            })
            .collect();
        h.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    all.sort_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

struct Person {
    name: String,
    father: String,
    mother: String,
    group: String,
}

/// The high-coverage genotypes of the 1000 Genomes Project at the sites of the table, and its
/// pedigree: are relatives recognised, and does the ancestry fit the group of each person?
fn thousand_genomes(dir: &str, ped: &str, out: &str) -> Res<()> {
    let dir = std::path::Path::new(dir);
    let names: Vec<String> = read(&dir.join("samples.txt"))?.lines().map(|s| s.to_string()).collect();
    let known: HashMap<String, Person> = read(ped.as_ref())?
        .lines()
        .skip(1)
        .map(|l| l.split_whitespace().map(|x| x.to_string()).collect::<Vec<_>>())
        .filter(|c| c.len() >= 7)
        .map(|c| (c[1].clone(), Person { name: c[1].clone(), father: c[2].clone(), mother: c[3].clone(), group: c[6].clone() }))
        .collect();
    let people: Vec<&Person> = names.iter().map(|n| known.get(n).ok_or(format!("{n} is not in the pedigree"))).collect::<Res<_>>()?;

    let contigs: Vec<String> = (1..=22).map(|c| format!("chr{c}")).chain(["chrX".into()]).collect();
    let empty = Fingerprint::builtin_for(&contigs, Build::Grch38);
    let mut place: HashMap<(String, u64), usize> = HashMap::new();
    for (i, s) in empty.sites.iter().enumerate() {
        place.insert((s.contig.clone(), s.pos + 1), i);
    }
    let mut table: Vec<Option<Vec<u8>>> = vec![None; empty.sites.len()];
    for e in std::fs::read_dir(dir).map_err(|e| e.to_string())? {
        let p = e.map_err(|e| e.to_string())?.path();
        if p.extension().is_none_or(|x| x != "tsv") {
            continue;
        }
        for l in read(&p)?.lines() {
            let c: Vec<&str> = l.split('\t').collect();
            let Some(&i) = c.get(1).and_then(|x| x.parse().ok()).and_then(|x| place.get(&(c[0].to_string(), x))) else { continue };
            let s = &empty.sites[i];
            if c[2].as_bytes() == [s.reference] && c[3].as_bytes() == [s.alt] && c[4].len() == names.len() {
                table[i] = Some(c[4].as_bytes().to_vec());
            }
        }
    }
    let covered = table.iter().flatten().count();
    let autosomal = panel_autosomal();
    let genotypes = parallel(names.len(), |k| {
        let mut g = vec![b'.'; autosomal.len()];
        for (i, t) in table.iter().enumerate() {
            if let Some(t) = t {
                g[empty.order[i]] = t[k];
            }
        }
        Genotypes::parse(&String::from_utf8(g).unwrap(), |i| autosomal[i])
    });

    let truth = |a: &Person, b: &Person| -> &'static str {
        let parent = |c: &Person, p: &Person| c.father == p.name || c.mother == p.name;
        if parent(a, b) || parent(b, a) {
            "parent-child"
        } else if a.father != "0" && a.mother != "0" && a.father == b.father && a.mother == b.mother {
            "siblings"
        } else {
            "none"
        }
    };
    struct Row {
        truth: &'static str,
        called: &'static str,
        same_group: bool,
        pair: Pair,
        names: (usize, usize),
    }
    let rows = parallel(names.len(), |i| {
        let mut v = Vec::new();
        let mut unrelated = [0u64; 2];
        for j in i + 1..names.len() {
            let p = compare(&genotypes[i], &genotypes[j]);
            let t = truth(people[i], people[j]);
            let same_group = people[i].group == people[j].group;
            if t == "none" && p.relation == Relation::Unrelated {
                unrelated[same_group as usize] += 1;
            } else {
                v.push(Row { truth: t, called: p.relation.key(), same_group, pair: p, names: (i, j) });
            }
        }
        (v, unrelated)
    });
    let mut counts: BTreeMap<(String, String), u64> = BTreeMap::new();
    let mut pairs = String::from("a\tb\tgroup_a\tgroup_b\tpedigree\tcalled\trelatedness\tibs0\tsites\n");
    let mut spread: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    for (v, u) in &rows {
        for (k, n) in u.iter().enumerate() {
            *counts.entry((["none, other group", "none, same group"][k].into(), "unrelated".into())).or_default() += n;
        }
        for r in v {
            let t = if r.truth == "none" { if r.same_group { "none, same group" } else { "none, other group" } } else { r.truth };
            *counts.entry((t.into(), r.called.into())).or_default() += 1;
            if r.truth != "none" {
                spread.entry(r.truth).or_default().push(r.pair.relatedness);
            }
            let (a, b) = (people[r.names.0], people[r.names.1]);
            let _ = writeln!(pairs, "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}", a.name, b.name, a.group, b.group, r.truth, r.called, r.pair.relatedness, r.pair.ibs0, r.pair.sites);
        }
    }
    let mut text = format!("measure\tpedigree\tcalled\tvalue\nsites\t\t\t{covered}\npeople\t\t\t{}\n", names.len());
    for ((t, c), n) in &counts {
        let _ = writeln!(text, "pairs\t{t}\t{c}\t{n}");
    }
    for (t, v) in &mut spread {
        v.sort_by(f64::total_cmp);
        let _ = writeln!(text, "relatedness_min\t{t}\t\t{:.3}\nrelatedness_median\t{t}\t\t{:.3}\nrelatedness_max\t{t}\t\t{:.3}", v[0], v[v.len() / 2], v[v.len() - 1]);
    }

    // ancestry from the same genotypes, as if every site had been read 30 times
    let shares = parallel(names.len(), |k| {
        let mut fp = empty.clone();
        for (c, t) in fp.counts.iter_mut().zip(&table) {
            *c = match t.as_ref().map(|t| t[k]) {
                Some(b'0') => Counts { reference: 30, alt: 0, other: 0 },
                Some(b'1') => Counts { reference: 15, alt: 15, other: 0 },
                Some(b'2') => Counts { reference: 0, alt: 30, other: 0 },
                _ => Counts::default(),
            };
        }
        ancestry(&fp, 200)
    });
    let of = |g: &str| match g {
        "AFR" => "afr",
        "AMR" => "amr",
        "EAS" => "eas",
        "EUR" => "nfe",
        _ => "sas",
    };
    let mut best: BTreeMap<(String, String), (u64, f64)> = BTreeMap::new();
    let mut each = format!("person\tgroup\t{}\n", empty.populations.join("\t"));
    for (p, s) in people.iter().zip(&shares) {
        let top = (0..s.len()).max_by(|a, b| s[*a].total_cmp(&s[*b])).unwrap();
        let own = empty.populations.iter().position(|x| x == of(&p.group)).unwrap();
        let e = best.entry((p.group.clone(), empty.populations[top].clone())).or_default();
        e.0 += 1;
        e.1 += s[own];
        let _ = writeln!(each, "{}\t{}\t{}", p.name, p.group, s.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join("\t"));
    }
    for ((g, t), (n, own)) in &best {
        let _ = writeln!(text, "ancestry_people\t{g}\t{t}\t{n}\nancestry_mean_own_share\t{g}\t{t}\t{:.3}", own / *n as f64);
    }
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    for (n, t) in [("thousand_genomes.tsv", &text), ("thousand_genomes_pairs.tsv", &pairs), ("thousand_genomes_ancestry.tsv", &each)] {
        std::fs::write(format!("{out}/{n}"), t).map_err(|e| format!("{out}/{n}: {e}"))?;
    }
    print!("{text}");
    Ok(())
}

/// Records of one person over the sites, with a hash of the read name for each.
struct Reads {
    name: String,
    contigs: Vec<(String, u64)>,
    records: Vec<Vec<u8>>,
}

fn reads(path: &str) -> Res<Reads> {
    let p = std::path::Path::new(path);
    let mut r = gc_io::bam::Reader::open(p, 2).map_err(|e| format!("{path}: {e}"))?;
    let contigs = r.header.refs.iter().map(|(n, l)| (n.clone(), *l as u64)).collect();
    let (mut rec, mut records) = (Vec::new(), Vec::new());
    while r.read_record(&mut rec).map_err(|e| format!("{path}: {e}"))? {
        records.push(rec.clone());
    }
    let name = p.file_stem().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    Ok(Reads { name, contigs, records })
}

/// Alleles from a share of the read pairs; `round` draws other pairs.
fn drawn(r: &Reads, share: f64, round: u8) -> Fingerprint {
    let names: Vec<String> = r.contigs.iter().map(|c| c.0.clone()).collect();
    let mut f = Fingerprint::builtin_for(&names, Build::Grch38);
    let mut name = Vec::new();
    for rec in &r.records {
        name.clear();
        name.extend_from_slice(&rec[32..31 + rec[8] as usize]);
        name.push(round);
        if (qc_wgs::repeats::name_hash(&name) as f64) < share * 2f64.powi(64) {
            f.push(rec);
        }
    }
    f
}

fn autosomal_bases(f: &Fingerprint) -> f64 {
    f.sites.iter().zip(&f.counts).filter(|(s, _)| qc_wgs::fingerprint::is_autosome(&s.contig)).map(|(_, c)| c.depth() as f64).sum()
}

const SHARES: [f64; 9] = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2];
const ROUNDS: u8 = 5;

/// Real reads of two persons mixed in known shares: is the foreign share found? The truth is the
/// share of bases at the sites that really came from the second person.
fn mixtures(paths: &[&str], out: &str, name: &str) -> Res<()> {
    let people: Vec<Reads> = paths.iter().map(|p| reads(p)).collect::<Res<_>>()?;
    if people.iter().any(|p| p.contigs != people[0].contigs) {
        return Err("the files have different contigs".into());
    }
    let pure: Vec<Fingerprint> = people.iter().map(|p| drawn(p, 1.0, 0)).collect();
    let depth: Vec<f64> = pure.iter().map(autosomal_bases).collect();
    let autosomal = panel_autosomal();
    let genotypes = |f: &Fingerprint| Genotypes::parse(&f.genotype_string(10), |i| autosomal[i]);
    let pure: Vec<Genotypes> = pure.iter().map(genotypes).collect();
    let mut jobs = Vec::new();
    for own in 0..people.len() {
        for foreign in (0..people.len()).filter(|f| *f != own) {
            for share in SHARES {
                for round in 0..ROUNDS {
                    jobs.push((own, foreign, share, round));
                }
            }
        }
    }
    let rows = parallel(jobs.len(), |i| {
        let (own, foreign, share, round) = jobs[i];
        // the sum of both stays at 85 % of the depth of the first person, so that every round
        // draws other reads even without foreign DNA
        let mut f = drawn(&people[own], 0.85 * (1.0 - share), round);
        let g = drawn(&people[foreign], (0.85 * share * depth[own] / depth[foreign]).min(1.0), round);
        let (a, b) = (autosomal_bases(&f), autosomal_bases(&g));
        f.merge(&g);
        let v = qc_wgs::facts::fingerprint_json(&f);
        let found = v["verunreinigung"]["anteil"].as_f64().unwrap_or(f64::NAN);
        let one = v["verunreinigung"]["an_herkunft_angepasst"]["anteil"].as_f64().unwrap_or(f64::NAN);
        let origin = v["verunreinigung"]["mit_zwei_herkuenften"]["herkunft_fremd"].as_array().and_then(|l| {
            let most = l.iter().max_by(|a, b| a["anteil"].as_f64().unwrap_or(0.0).total_cmp(&b["anteil"].as_f64().unwrap_or(0.0)))?;
            most["population"].as_str().map(|s| s.to_string())
        });
        let edge = |i: usize| v["verunreinigung"]["bereich"][i].as_f64().unwrap_or(f64::NAN);
        (own, foreign, share, round, b / (a + b), found, one, origin, v["mediantiefe"].as_u64().unwrap_or(0), [edge(0), edge(1)], v["verunreinigung"]["verwandte"].clone(), [&pure[own], &pure[foreign]].map(|p| {
            let mut r = compare(&genotypes(&f), p);
            r.relation = with_foreign(r.relation, found);
            r
        }))
    });
    let mut all = String::from("person\tforeign\tplanned\tround\ttrue\tfound\tfound_one_ancestry\tforeign_ancestry\tmedian_depth\tfrom\tto\trelative\tfound_if_relative\trelative_gain\trelation_to_person\trelatedness_to_person\trelation_to_foreign\trelatedness_to_foreign\n");
    for (own, foreign, share, round, truth, found, one, origin, d, [from, to], kin, [same, other]) in &rows {
        let _ = writeln!(all, "{}\t{}\t{share}\t{round}\t{truth:.5}\t{found:.5}\t{one:.5}\t{}\t{d}\t{from:.5}\t{to:.5}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{:.3}", people[*own].name, people[*foreign].name, origin.as_deref().unwrap_or("-"), kin["deutung"].as_str().unwrap_or("-"), kin["anteil"], kin["log_likelihood_gewinn"], same.relation.key(), same.relatedness, other.relation.key(), other.relatedness);
    }
    let mut sum = String::from("planned\tmixtures\tmean_error\tlargest_error\tmean_error_one_ancestry\tlargest_error_one_ancestry\trange_holds\ttaken_for_relative\n");
    for share in SHARES {
        let mixed: Vec<_> = rows.iter().filter(|r| r.2 == share).collect();
        let errors = |found: &dyn Fn(usize) -> f64| {
            let e: Vec<f64> = (0..mixed.len()).map(|i| found(i) - mixed[i].4).collect();
            let largest = e.iter().fold(0.0, |a: f64, b| if b.abs() > a.abs() { *b } else { a });
            format!("{:.5}\t{largest:.5}", e.iter().sum::<f64>() / e.len() as f64)
        };
        // rounded to five digits like the range
        let holds = mixed.iter().filter(|r| r.9[0] - 5e-6 <= r.4 && r.4 <= r.9[1] + 5e-6).count();
        let _ = writeln!(sum, "{share}\t{}\t{}\t{}\t{holds}\t{}", mixed.len(), errors(&|i| mixed[i].5), errors(&|i| mixed[i].6), mixed.iter().filter(|r| r.10["deutung"] == "erkannt").count());
    }
    print!("{sum}");
    let out = std::path::Path::new(out);
    std::fs::write(out.join(format!("{name}_all.tsv")), all).map_err(|e| e.to_string())?;
    std::fs::write(out.join(format!("{name}.tsv")), sum).map_err(|e| e.to_string())
}

/// The same files with fewer and fewer read pairs: does the foreign share stay, down to a depth of
/// about one? Compared with a share of 5 % of another person as well, mixed into the first file.
fn thinned(out: &str, paths: &[&str]) -> Res<()> {
    let people: Vec<Reads> = paths.iter().map(|p| reads(p)).collect::<Res<_>>()?;
    let depth: Vec<f64> = people.iter().map(|p| autosomal_bases(&drawn(p, 1.0, 0))).collect();
    let mut jobs = Vec::new();
    for own in 0..people.len() {
        for foreign in [0.0, 0.05] {
            for share in [0.9, 0.3, 0.15, 0.07, 0.04, 0.02] {
                for round in 0..ROUNDS {
                    jobs.push((own, foreign, share, round));
                }
            }
        }
    }
    let rows = parallel(jobs.len(), |i| {
        let (own, foreign, share, round) = jobs[i];
        let other = (own + 1) % people.len();
        let mut f = drawn(&people[own], share * (1.0 - foreign), round);
        let sites = f.sites.iter().filter(|s| qc_wgs::fingerprint::is_autosome(&s.contig)).count() as f64;
        if foreign > 0.0 {
            f.merge(&drawn(&people[other], share * foreign * depth[own] / depth[other], round));
        }
        let v = qc_wgs::facts::fingerprint_json(&f);
        let c = &v["verunreinigung"];
        let n = |x: &serde_json::Value| x.as_f64().unwrap_or(f64::NAN);
        (own, foreign, share, autosomal_bases(&f) / sites, n(&c["anteil"]), n(&c["bereich"][0]), n(&c["bereich"][1]))
    });
    let mut all = String::from("person\tadded\tmean_depth\tfound\tfrom\tto\n");
    for (own, foreign, _, d, found, from, to) in &rows {
        let _ = writeln!(all, "{}\t{foreign}\t{d:.2}\t{found:.5}\t{from:.5}\t{to:.5}", people[*own].name);
    }
    // against the mean of the same person at the largest depth
    let mut sum = String::from("added\tkept\tfiles\tmean_depth\tmean_difference\tlargest_difference\tinterval_holds\n");
    for foreign in [0.0, 0.05] {
        for share in [0.9, 0.3, 0.15, 0.07, 0.04, 0.02] {
            let these: Vec<_> = rows.iter().filter(|r| r.1 == foreign && r.2 == share).collect();
            let full = |own: usize| {
                let f: Vec<f64> = rows.iter().filter(|r| r.0 == own && r.1 == foreign && r.2 == 0.9).map(|r| r.4).collect();
                f.iter().sum::<f64>() / f.len() as f64
            };
            let e: Vec<f64> = these.iter().map(|r| r.4 - full(r.0)).collect();
            let n = these.len() as f64;
            let largest = e.iter().fold(0.0, |a: f64, b| if b.abs() > a.abs() { *b } else { a });
            let holds = these.iter().filter(|r| r.5 <= full(r.0) && full(r.0) <= r.6).count();
            let _ = writeln!(sum, "{foreign}\t{share}\t{n}\t{:.2}\t{:.5}\t{largest:.5}\t{holds}", these.iter().map(|r| r.3).sum::<f64>() / n, e.iter().sum::<f64>() / n);
        }
    }
    print!("{sum}");
    let out = std::path::Path::new(out);
    std::fs::write(out.join("thinned_all.tsv"), all).map_err(|e| e.to_string())?;
    std::fs::write(out.join("thinned.tsv"), sum).map_err(|e| e.to_string())
}

/// Stretches of the reference that a record covers with a base.
type Blocks = Vec<(usize, usize)>;

fn blocks(rec: &[u8]) -> Blocks {
    let mut at = i32::from_le_bytes(rec[4..8].try_into().unwrap()) as usize;
    let ops = u16::from_le_bytes([rec[12], rec[13]]) as usize;
    let from = 32 + rec[8] as usize;
    let mut out = Vec::new();
    for c in rec[from..from + 4 * ops].chunks(4) {
        let c = u32::from_le_bytes(c.try_into().unwrap());
        let n = (c >> 4) as usize;
        match c & 15 {
            0 | 7 | 8 => {
                out.push((at, at + n));
                at += n;
            }
            2 | 3 => at += n,
            _ => {}
        }
    }
    out
}

/// Coverage per fragment counted the slow and plain way (one number per position, the overlap of
/// each pair taken off again) against the file `--per-base` of qc-wgs, position by position.
fn coverage(bam: &str, per_base: &str, out: &str) -> Res<()> {
    let r = reads(bam)?;
    let mut depth: HashMap<usize, Vec<i32>> = HashMap::new();
    let mut waiting: HashMap<(usize, Vec<u8>), Blocks> = HashMap::new();
    for rec in &r.records {
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        let int = |a: usize| i32::from_le_bytes(rec[a..a + 4].try_into().unwrap());
        if flag & 0x704 != 0 || int(0) < 0 {
            continue;
        }
        let tid = int(0) as usize;
        let d = depth.entry(tid).or_insert_with(|| vec![0; r.contigs[tid].1 as usize]);
        let b = blocks(rec);
        let mut change = |s: usize, e: usize, by: i32| d[s..e.min(r.contigs[tid].1 as usize)].iter_mut().for_each(|x| *x += by);
        b.iter().for_each(|&(s, e)| change(s, e, 1));
        if flag & 0x800 != 0 || int(20) != int(0) {
            continue;
        }
        let key = (tid, rec[32..31 + rec[8] as usize].to_vec());
        match waiting.remove(&key) {
            Some(mate) => {
                for &(s, e) in &b {
                    for &(s2, e2) in &mate {
                        if s.max(s2) < e.min(e2) {
                            change(s.max(s2), e.min(e2), -1);
                        }
                    }
                }
            }
            None => {
                waiting.insert(key, b);
            }
        }
    }
    let covered: usize = depth.values().map(|d| d.iter().filter(|x| **x > 0).count()).sum();
    let (mut different, mut largest, mut positions) = (0u64, 0i32, 0u64);
    let file = std::fs::File::open(per_base).map_err(|e| format!("{per_base}: {e}"))?;
    for l in std::io::BufRead::lines(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(file))) {
        let l = l.map_err(|e| e.to_string())?;
        let c: Vec<&str> = l.split('\t').collect();
        let (s, e, n): (usize, usize, i32) = (c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].parse().unwrap());
        let tid = r.contigs.iter().position(|x| x.0 == c[0]).ok_or(format!("{} is not in the BAM", c[0]))?;
        positions += (e - s) as u64;
        let mut check = |x: i32, times: u64| {
            if x != n {
                different += times;
                largest = largest.max((x - n).abs());
            }
        };
        match depth.get(&tid) {
            Some(d) => d[s..e].iter().for_each(|x| check(*x, 1)),
            None => check(0, (e - s) as u64),
        }
    }
    let t = format!("sample\tpositions\tcovered\tdifferent\tlargest_difference\n{}\t{positions}\t{covered}\t{different}\t{largest}\n", r.name);
    print!("{t}");
    std::fs::write(std::path::Path::new(out).join("coverage.tsv"), t).map_err(|e| e.to_string())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let a: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
    let r = match a[..] {
        ["thousand-genomes", dir, ped, out] => thousand_genomes(dir, ped, out),
        ["coverage", bam, per_base, out] => coverage(bam, per_base, out),
        ["originals", dir, out] => originals::run(dir, out),
        ["thinned", out, ref bams @ ..] if bams.len() > 1 => thinned(out, bams),
        ["sex", dir, ped, out] => sex::run(dir, ped, out),
        ["giab", dir, out] => giab::run(dir, out),
        ["platforms", dir, out, ref bams @ ..] if !bams.is_empty() => giab::platforms(dir, out, bams),
        ["mixtures", out, ref bams @ ..] if bams.len() > 1 => mixtures(bams, out, "mixtures"),
        ["family", out, ref bams @ ..] if bams.len() > 1 => mixtures(bams, out, "family"),
        ["unseen", out, ref bams @ ..] if bams.len() > 1 => mixtures(bams, out, "unseen"),
        _ => Err("usage:\n  qc-wgs-validate thousand-genomes GENOTYPE_FOLDER PEDIGREE.txt OUT_FOLDER\n  qc-wgs-validate mixtures OUT_FOLDER A.bam B.bam [C.bam ...]\n  qc-wgs-validate family | unseen OUT_FOLDER A.bam B.bam [...] (as mixtures, other file names)\n  qc-wgs-validate coverage FILE.bam FILE.per-base.bed.gz OUT_FOLDER\n  qc-wgs-validate thinned OUT_FOLDER A.bam B.bam [C.bam ...]\n  qc-wgs-validate sex INDEX_FOLDER PEDIGREE.txt OUT_FOLDER\n  qc-wgs-validate giab FOLDER OUT_FOLDER\n  qc-wgs-validate platforms GIAB_FOLDER OUT_FOLDER HG002.bam [...]\n  qc-wgs-validate originals FOLDER_WITH_BOTH_RESULTS OUT_FOLDER".into()),
    };
    if let Err(e) = r {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
