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
    for r in rows {
        assert!(readme.contains(&r), "README lacks: {r}");
    }
}
