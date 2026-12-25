//! The numbers in the README are those of `validation/results`.
use std::collections::HashMap;

fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

#[test]
fn numbers_come_from_the_results() {
    let readme = include_str!("../README.md").replace("\r\n", "\n");
    let mut n: HashMap<(&str, &str, &str), u64> = HashMap::new();
    for l in include_str!("../validation/results/thousand_genomes.tsv").lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        if let Ok(v) = c[3].parse() {
            n.insert((c[0], c[1], c[2]), v);
        }
    }
    let sum = |m: &str, truth: &str| n.iter().filter(|(k, _)| k.0 == m && k.1.starts_with(truth)).map(|x| x.1).sum::<u64>();
    let mut rows = vec![];
    for (what, truth) in [("Parent and child recognised", "parent-child"), ("Siblings recognised", "siblings")] {
        rows.push(format!("| {what} | {} | {} |", thousands(n[&("pairs", truth, truth)]), thousands(sum("pairs", truth))));
    }
    for (group, own) in [("EAS", "eas"), ("EUR", "nfe"), ("SAS", "sas"), ("AFR", "afr"), ("AMR", "amr")] {
        let m = "ancestry_people";
        rows.push(format!("| Largest ancestry share fits, {group} | {} | {} |", thousands(n[&(m, group, own)]), thousands(sum(m, group))));
    }
    let first: u64 = n.iter().filter(|(k, _)| k.0 == "pairs" && k.1.starts_with("none") && matches!(k.2, "parent-child" | "siblings")).map(|x| x.1).sum();
    rows.push(format!("Of {} pairs", thousands(sum("pairs", "none"))));
    rows.push(format!("related, {first} were called"));
    let c: Vec<&str> = include_str!("../validation/results/coverage.tsv").lines().nth(1).unwrap().split('\t').collect();
    rows.push(format!("{} of\n{} covered positions differ", c[3], thousands(c[2].parse().unwrap())));
    for l in include_str!("../validation/results/mixtures.tsv").lines().skip(1) {
        let c: Vec<f64> = l.split('\t').map(|v| v.parse().unwrap()).collect();
        if matches!(c[0], 0.0025 | 0.005 | 0.02) {
            continue; // not in the README
        }
        rows.push(format!("| {} % | {:.2} | {:.2} |", (c[0] * 100.0).round(), c[3].abs() * 100.0, c[5].abs() * 100.0));
    }
    for l in include_str!("../validation/results/giab_genotypes.tsv").lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        if c[1] == "qc-wgs" {
            let n: Vec<String> = c[2..].iter().map(|x| thousands(x.parse().unwrap())).collect();
            rows.push(format!("| {} | {} |", c[0], n.join(" | ")));
        }
    }
    for l in include_str!("../validation/results/giab_foreign.tsv").lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        let share = |i: usize| c[i].parse::<f64>().unwrap() * 100.0;
        rows.push(format!("| {} | {:.2} % | {:.2} % | {:.2} % |", c[0], share(3), share(4), share(5)));
    }
    for l in include_str!("../validation/results/thinned.tsv").lines().skip(1).filter(|l| l.starts_with("0\t")) {
        let c: Vec<&str> = l.split('\t').collect();
        let n = |i: usize| c[i].parse::<f64>().unwrap();
        rows.push(format!("| {:.1}x | {:.2} | {} of {} |", n(3), n(5).abs() * 100.0, c[6], c[2]));
    }
    let times: Vec<Vec<&str>> = include_str!("../validation/results/originals_times.tsv").lines().skip(1).map(|l| l.split('\t').collect()).collect();
    let time = |part: &str, tool: &str| {
        let t: Vec<f64> = times.iter().filter(|t| t[0] == part && t[1] == tool).map(|t| t[4].parse().unwrap()).collect();
        (t.iter().fold(f64::MAX, |a, b| a.min(*b)), t.iter().fold(0.0, |a: f64, b| a.max(*b)))
    };
    let (a, b, c) = (time("genome", "mosdepth"), time("genome", "qc-wgs"), time("genome", "flagstat").0);
    rows.push(format!("| {:.0} to {:.0} s | {:.0} to {:.0} s for everything |", a.0, a.1, b.0, b.1));
    rows.push(format!("| {c:.0} s | in the same pass |"));
    rows.push(format!("0.65 % | {:.0} s |", time("genome", "verifybamid2").0));
    rows.push(format!("| {:.0} s | {:.0} s |", time("chr20", "fastqc").0, time("chr20", "qc-wgs").0));
    rows.push(format!("| {:.0} s | {:.0} s |", time("sample", "telseq").0, time("sample", "qc-wgs").0));
    let both: HashMap<(&str, &str), (&str, &str)> = include_str!("../validation/results/originals.tsv").lines().skip(1).map(|l| { let c: Vec<&str> = l.split('\t').collect(); ((c[1], c[2]), (c[3], c[4])) }).collect();
    let genotypes = |f: fn(&(&str, &str)) -> u64| ["n_hom_ref", "n_het", "n_hom_alt"].iter().map(|m| f(&both[&("Somalier", *m)])).sum::<u64>();
    rows.push(format!("| {} genotypes | {} |", thousands(genotypes(|x| x.0.parse().unwrap())), thousands(genotypes(|x| x.1.parse().unwrap()))));
    let t = both[&("TelSeq", "telomere length, kb")];
    rows.push(format!("| {} kb | {} kb |", t.0, t.1));
    let m = both[&("mosdepth", "mean")];
    rows.push(format!("| mean {}x | {}x |", m.0, m.1));
    for l in include_str!("../validation/results/sex.tsv").lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        let n: Vec<String> = c[2..6].iter().map(|x| thousands(x.parse().unwrap())).collect();
        rows.push(format!("| {} | {} | {} |", c[0].replace("grch", "GRCh"), c[1], n.join(" | ")));
    }
    for r in rows {
        assert!(readme.contains(&r), "README lacks: {r}");
    }
}
