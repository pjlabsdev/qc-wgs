//! Measures qc-wgs against truth that does not come from the tools it replaces, and writes the
//! numbers of README and report to `validation/results`. See validation/README.md.
use qc_wgs::fingerprint::{Build, Counts, Fingerprint, ancestry, panel_autosomal};
use qc_wgs::relate::{Genotypes, Pair, Relation, compare};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};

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
        ancestry(&fp, 10, 200)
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

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let a: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
    let r = match a[..] {
        ["thousand-genomes", dir, ped, out] => thousand_genomes(dir, ped, out),
        _ => Err("usage:\n  qc-wgs-validate thousand-genomes GENOTYPE_FOLDER PEDIGREE.txt OUT_FOLDER".into()),
    };
    if let Err(e) = r {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
