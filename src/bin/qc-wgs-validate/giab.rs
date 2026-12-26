//! The seven reference samples of GIAB, sequenced together: genotypes against the benchmark, and
//! how much DNA of the others is really in each file. The latter needs no allele frequencies: at
//! sites where a person is homozygous, a base of the other allele comes from somebody else, and
//! the known genotypes of the other six tell from whom.
use crate::{Res, drawn, reads};
use qc_wgs::fingerprint::{Fingerprint, Genotype, is_autosome};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// From this depth on a site gets a genotype (as in the program).
const MIN_DEPTH: u32 = 10;

fn number(g: Genotype) -> Option<u8> {
    match g {
        Genotype::HomRef => Some(0),
        Genotype::Het => Some(1),
        Genotype::HomAlt => Some(2),
        Genotype::Unknown => None,
    }
}

/// Genotypes of the benchmark at the sites: outside its regions and at other alleles `None`.
fn benchmark(dir: &Path, name: &str, fp: &Fingerprint) -> Res<Option<Vec<Option<u8>>>> {
    let vcf = dir.join(format!("{name}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"));
    let bed = dir.join(format!("{name}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"));
    if !vcf.exists() || !bed.exists() {
        return Ok(None);
    }
    let mut regions: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for l in crate::read(&bed)?.lines() {
        let c: Vec<&str> = l.split('\t').collect();
        if let (Some(Ok(s)), Some(Ok(e))) = (c.get(1).map(|x| x.parse()), c.get(2).map(|x| x.parse())) {
            regions.entry(c[0].to_string()).or_default().push((s, e));
        }
    }
    regions.values_mut().for_each(|r| r.sort_unstable());
    let inside = |contig: &str, pos: u64| {
        let Some(r) = regions.get(contig) else { return false };
        let i = r.partition_point(|x| x.0 <= pos);
        i > 0 && pos < r[i - 1].1
    };
    let mut out: Vec<Option<u8>> = fp.sites.iter().map(|s| (is_autosome(&s.contig) && inside(&s.contig, s.pos)).then_some(0)).collect();
    let place: HashMap<(&str, u64), usize> = fp.sites.iter().enumerate().map(|(i, s)| ((s.contig.as_str(), s.pos), i)).collect();
    let file = std::fs::File::open(&vcf).map_err(|e| format!("{}: {e}", vcf.display()))?;
    for l in BufReader::new(flate2::read::MultiGzDecoder::new(file)).lines() {
        let l = l.map_err(|e| e.to_string())?;
        if l.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = l.split('\t').collect();
        let Some(&i) = c.get(1).and_then(|p| p.parse::<u64>().ok()).and_then(|p| place.get(&(c[0], p.checked_sub(1)?))) else { continue };
        if out[i].is_some() {
            let s = &fp.sites[i];
            let same = c[3].as_bytes() == [s.reference] && c[4].as_bytes() == [s.alt];
            out[i] = same.then(|| c[9].split(':').next().unwrap_or("").chars().filter(|x| *x == '1').count() as u8);
        }
    }
    Ok(Some(out))
}

/// Genotypes as the program gives them; without `lost` also where reads of one allele may be missing.
fn genotypes_of(fp: &Fingerprint, lost: bool) -> Vec<Option<u8>> {
    let gone = fp.lost();
    fp.counts.iter().zip(gone).map(|(c, gone)| if lost && gone { None } else { number(c.genotype(MIN_DEPTH)) }).collect()
}

/// Right, wrong and open genotypes where the benchmark has one.
fn compared(truth: &[Option<u8>], found: &[Option<u8>]) -> (u32, u32, u32) {
    let (mut right, mut wrong, mut open) = (0, 0, 0);
    for (t, g) in truth.iter().zip(found).filter_map(|(t, g)| t.map(|t| (t, g))) {
        match g {
            None => open += 1,
            Some(g) if *g == t => right += 1,
            Some(_) => wrong += 1,
        }
    }
    (right, wrong, open)
}

/// HG002 from other sequencing machines, read by read against the benchmark. Sites a file does not
/// cover at all are left out, because some of the files hold only a part of the table.
pub fn platforms(dir: &str, out: &str, files: &[&str]) -> Res<()> {
    let mut table = String::from("file\trule\tdepth\tsites\tright\twrong\topen\tforeign\tfrom\tto\n");
    for file in files {
        let r = reads(file)?;
        let fp = drawn(&r, 1.0, 0);
        let mut truth = benchmark(Path::new(dir), "HG002", &fp)?.ok_or("HG002: benchmark VCF and BED are missing")?;
        let mut depths = Vec::new();
        for (i, t) in truth.iter_mut().enumerate() {
            match fp.counts[i].depth() + fp.counts[i].other + fp.low[i] {
                0 => *t = None,
                d => depths.push(d),
            }
        }
        depths.sort_unstable();
        let foreign = &qc_wgs::facts::fingerprint_json(&fp)["verunreinigung"];
        for (rule, lost) in [("qc-wgs", true), ("QC_WGS_LOST_READS=0", false)] {
            let (right, wrong, open) = compared(&truth, &genotypes_of(&fp, lost));
            let _ = writeln!(
                table,
                "{}\t{rule}\t{}\t{}\t{right}\t{wrong}\t{open}\t{}\t{}\t{}",
                r.name,
                depths.get(depths.len() / 2).copied().unwrap_or(0),
                right + wrong + open,
                if lost { foreign["anteil"].to_string() } else { "-".into() },
                if lost { foreign["bereich"][0].to_string() } else { "-".into() },
                if lost { foreign["bereich"][1].to_string() } else { "-".into() },
            );
        }
    }
    print!("{table}");
    std::fs::write(Path::new(out).join("platforms.tsv"), table).map_err(|e| e.to_string())
}

/// Shares of several sources in counts that follow a Poisson distribution, by
/// expectation-maximisation. A row holds the foreign bases, the depth, and per source the share of
/// its bases that would show.
fn shares(rows: &[(f64, f64, Vec<f64>)]) -> Vec<f64> {
    let n = rows.first().map_or(0, |r| r.2.len());
    let mut w = vec![1e-3; n];
    let all: Vec<f64> = (0..n).map(|j| rows.iter().map(|r| r.1 * r.2[j]).sum()).collect();
    for _ in 0..20_000 {
        let mut next = vec![0.0; n];
        for (k, _, x) in rows.iter().filter(|r| r.0 > 0.0) {
            let sum: f64 = w.iter().zip(x).map(|(w, x)| w * x).sum();
            if sum > 0.0 {
                (0..n).for_each(|j| next[j] += k * w[j] * x[j] / sum);
            }
        }
        (0..n).for_each(|j| w[j] = if all[j] > 0.0 { next[j] / all[j] } else { 0.0 });
    }
    w
}

pub fn run(dir: &str, out: &str) -> Res<()> {
    let dir = Path::new(dir);
    let mut paths: Vec<_> = (1..=7).map(|i| dir.join(format!("HG00{i}.bam"))).filter(|p| p.exists()).collect();
    paths.sort();
    if paths.len() < 3 {
        return Err(format!("{}: at least three of HG001.bam to HG007.bam are needed", dir.display()));
    }
    let people: Vec<(String, Fingerprint)> = paths
        .iter()
        .map(|p| reads(&p.to_string_lossy()).map(|r| (r.name.clone(), drawn(&r, 1.0, 0))))
        .collect::<Res<_>>()?;
    let mut table = String::from("sample\trule\tsites\tright\twrong\topen\n");
    let mut genotypes: Vec<Vec<Option<u8>>> = Vec::new();
    for (name, fp) in &people {
        let mut mine = genotypes_of(fp, true);
        if let Some(truth) = benchmark(dir, name, fp)? {
            // Somalier 0.3: a homozygous site with more than 1 % of the other allele stays open
            let somalier: Vec<Option<u8>> = fp
                .counts
                .iter()
                .map(|c| {
                    let (d, share) = (c.depth(), c.alt as f64 / c.depth().max(1) as f64);
                    if d < 7 || 10 * c.other > d + c.other {
                        return None;
                    }
                    match share {
                        x if x < 0.01 => Some(0),
                        x if x > 0.99 => Some(2),
                        x if (0.3..=0.7).contains(&x) => Some(1),
                        _ => None,
                    }
                })
                .collect();
            for (rule, g) in [("qc-wgs", &mine), ("limits of Somalier", &somalier)] {
                let (right, wrong, open) = compared(&truth, g);
                let _ = writeln!(table, "{name}\t{rule}\t{}\t{right}\t{wrong}\t{open}", right + wrong + open);
            }
            // where the benchmark says nothing, the site is left out below
            for (g, t) in mine.iter_mut().zip(&truth) {
                *g = g.and(*t);
            }
        }
        genotypes.push(mine);
    }

    let mut pool = String::from("sample\tsites\tforeign_bases\treal_share\tvisible_share\tfound\tfrom\n");
    for (k, (name, fp)) in people.iter().enumerate() {
        let mut depths: Vec<u32> = fp.sites.iter().zip(&fp.counts).filter(|(s, c)| is_autosome(&s.contig) && c.depth() > 0).map(|x| x.1.depth()).collect();
        depths.sort_unstable();
        let most = 2 * depths.get(depths.len() / 2).copied().unwrap_or(0);
        let mut rows = Vec::new();
        for (i, c) in fp.counts.iter().enumerate() {
            let Some(own @ (0 | 2)) = genotypes[k][i] else { continue };
            let d = c.depth();
            let foreign = if own == 0 { c.alt } else { c.reference };
            // a quarter and more is no foreign DNA of this size but an error of the site
            if !is_autosome(&fp.sites[i].contig) || !(15..=most).contains(&d) || 4 * foreign >= d {
                continue;
            }
            let shows = |alt_share: f64| if own == 0 { alt_share } else { 1.0 - alt_share };
            let others: Option<Vec<f64>> = (0..people.len()).filter(|o| *o != k).map(|o| genotypes[o][i].map(|g| shows(g as f64 / 2.0))).collect();
            if let Some(mut x) = others {
                x.push(shows(fp.sites[i].af)); // somebody else
                x.push(1.0); // read errors
                rows.push((foreign as f64, d as f64, x));
            }
        }
        let w = shares(&rows);
        let n = people.len(); // the others and somebody else
        let real: f64 = w[..n].iter().sum();
        let seen: f64 = rows.iter().map(|r| r.2[..n].iter().zip(&w).map(|(x, w)| x * w).sum::<f64>()).sum();
        let stranger: f64 = rows.iter().map(|r| r.2[n - 1]).sum();
        let found = qc_wgs::facts::fingerprint_json(fp)["verunreinigung"]["anteil"].as_f64().unwrap_or(f64::NAN);
        let names = people.iter().enumerate().filter(|(o, _)| *o != k).map(|(_, p)| p.0.as_str()).chain(["somebody else"]);
        let from: Vec<String> = names.zip(&w).filter(|(_, w)| **w >= 5e-6).map(|(p, w)| format!("{p} {w:.5}")).collect();
        let bases: f64 = rows.iter().map(|r| r.0).sum();
        let _ = writeln!(pool, "{name}\t{}\t{bases}\t{real:.5}\t{:.5}\t{found:.5}\t{}", rows.len(), seen / stranger, from.join(", "));
    }
    print!("{table}\n{pool}");
    let out = Path::new(out);
    std::fs::write(out.join("giab_genotypes.tsv"), table).map_err(|e| e.to_string())?;
    std::fs::write(out.join("giab_foreign.tsv"), pool).map_err(|e| e.to_string())
}
