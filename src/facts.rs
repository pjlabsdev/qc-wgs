//! Überblick über eine BAM als Faktendatei (`genome.bamqc.v1`): `PREFIX.json`.
//!
//! Die Zahlen kommen aus einem Durchlauf über die Datensätze ([`crate::BamQc`]), aus dem Kopf
//! der BAM und, wenn vorhanden, aus dem Lauf-Protokoll von `fq2bam`. Bericht und Seite werden nur
//! aus der Faktendatei gesetzt.

use std::path::Path;

use crate::{BamQc, HistSummary};
use serde_json::{Value, json};

/// Schema der Faktendatei. Die Schlüssel sind deutsch, weil `genome fq2bam` dieselbe Datei
/// schreibt; neue Felder kommen nur dazu.
pub const SCHEMA: &str = "genome.bamqc.v1";

/// Gruppe eines Contigs nach seinem Namen (GRCh38 mit und ohne `chr`).
pub fn contig_group(name: &str) -> &'static str {
    let n = name.strip_prefix("chr").unwrap_or(name);
    if matches!(n.parse::<u32>(), Ok(1..=22)) && !n.starts_with('0') {
        "autosom"
    } else if n == "X" || n == "Y" {
        "geschlecht"
    } else if n == "M" || n == "MT" {
        "mito"
    } else if name.ends_with("_decoy") {
        "decoy"
    } else if name.ends_with("_alt") {
        "alt"
    } else if name.starts_with("HLA-") {
        "hla"
    } else if n == "EBV" {
        "ebv"
    } else if name.contains("_random") || name.starts_with("chrUn") || name.starts_with("Un_") {
        "unplatziert"
    } else {
        "andere"
    }
}

fn round_to(x: f64, d: i32) -> f64 {
    let f = 10f64.powi(d);
    (x * f).round() / f
}

fn share(part: u64, whole: u64) -> Value {
    if whole > 0 {
        json!(part as f64 / whole as f64)
    } else {
        Value::Null
    }
}

/// Nur die besetzten Fächer als `[[wert, anzahl], …]`.
fn sparse(hist: &[u64]) -> Value {
    Value::Array(
        hist.iter()
            .enumerate()
            .filter(|(_, c)| **c > 0)
            .map(|(v, c)| json!([v, c]))
            .collect(),
    )
}

/// Quantil `p` (0 bis 1) einer Verteilung über ganze Werte, wie FastQC (kleinster Wert, bei dem
/// die Summe `p` des Ganzen erreicht).
fn quantile(hist: &[u64], p: f64) -> Value {
    let total: u64 = hist.iter().sum();
    if total == 0 {
        return Value::Null;
    }
    let want = (p * total as f64).ceil().max(1.0) as u64;
    let mut seen = 0u64;
    for (v, c) in hist.iter().enumerate() {
        seen += c;
        if seen >= want {
            return json!(v);
        }
    }
    json!(hist.len() - 1)
}

/// Mindesttiefe für einen Genotyp an einer Fingerabdruck-Stelle (Somalier nimmt 7; 10 hält
/// die Fehlrate bei 30x klein und lässt bei 30x noch über 95 % der Stellen zu).
const FP_MIN_DEPTH: u32 = 10;
/// Kleinster Lesefehler je Base für die Schätzung fremder DNA. Der Fehler selbst wird aus den
/// Daten geschätzt: Basen, die weder Ref noch Alt sind, zählen zwei der drei möglichen falschen
/// Basen, also ist der Fehler zur Alt-Base die Hälfte ihres Anteils. Ein fester Wert von 0,005
/// war an GIAB-Mischungen zehnmal zu hoch (gemessen 0,0016 andere Basen) und deutete kleine
/// Anteile fremder DNA als Lesefehler: 5 % wurden zu 3,6 %, 1 % zu 0.
const FP_ERR_MIN: f64 = 1e-4;

/// Gewinn an Log-Likelihood, ab dem die Schätzung mit eigener Herkunft für die fremde Person gilt
/// und deren Herkunft genannt wird. Bei Mischungen aus zwei Menschen derselben Gruppe (HG00096,
/// HG00097) lag er höchstens bei 15; darunter ist die Schätzung mit einer Herkunft genauer (bei
/// 0,25 % fremder DNA im Mittel 0,03 statt 0,04 Punkte daneben).
const FP_ORIGIN_GAIN: f64 = 20.0;

/// Ab diesem Gewinn gilt die fremde DNA als die eines nahen Verwandten, unter dem zweiten Wert ist
/// er ausgeschlossen, dazwischen ist beides möglich. Gemessen mit `qc-wgs-validate mixtures`: Bei
/// 540 Mischungen Fremder war der Gewinn höchstens 0,6; bei Elternteil und Kind (HG002, HG003,
/// HG004) ab 10 % mindestens 10,8 und bei 5 % höchstens 7,6.
const FP_RELATIVE_GAIN: f64 = 10.0;
const FP_RELATIVE_OUT: f64 = -50.0;
/// Fehler des Modells als Anteil des Schätzwerts. Der Bereich aus der Likelihood kennt nur den
/// Zufall der Reads und enthielt bei 5 bis 20 % fremder DNA nur 127 von 180 wahren Werten.
const FP_MODEL_ERROR: f64 = 0.03;

/// Proben-Fingerabdruck, Herkunft und Verunreinigung, siehe `crate::fingerprint`.
pub fn fingerprint_json(fp: &crate::fingerprint::Fingerprint) -> Value {
    use crate::fingerprint::{Genotype, PARENT_CHILD, SIBLINGS, ancestry, contamination, contamination_by, is_autosome, is_x};
    let n = fp.sites.len();
    let (mut auto_called, mut auto_het, mut x_called, mut x_het) = (0u64, 0u64, 0u64, 0u64);
    let mut depths: Vec<u32> = Vec::with_capacity(n);
    let lost = fp.lost();
    for (i, (site, c)) in fp.sites.iter().zip(&fp.counts).enumerate() {
        let g = if lost[i] { Genotype::Unknown } else { c.genotype(FP_MIN_DEPTH) };
        let auto = is_autosome(&site.contig);
        // Nur Stellen mit Reads: Bei einer Teil-BAM (eine Region, ein Ausschnitt) läge der
        // Median sonst bei 0, und die Höchsttiefe würfe fast alle Stellen weg.
        if auto && c.depth() > 0 {
            depths.push(c.depth());
        }
        if g != Genotype::Unknown {
            if auto {
                auto_called += 1;
                auto_het += (g == Genotype::Het) as u64;
            } else if is_x(&site.contig) {
                x_called += 1;
                x_het += (g == Genotype::Het) as u64;
            }
        }
    }
    depths.sort_unstable();
    let median = depths.get(depths.len() / 2).copied().unwrap_or(0);
    let ratio = |a: u64, b: u64| {
        if b == 0 {
            Value::Null
        } else {
            json!(round_to(a as f64 / b as f64, 4))
        }
    };
    let weights = ancestry(fp, 200);
    // Stellen mit mehr als der doppelten Mediantiefe fallen weg (Kopienzahl, Wiederholungen).
    let max_depth = (2 * median).max(FP_MIN_DEPTH);
    // Ein drittes Allel ist kein Lesefehler: Es machte die Fehlerrate dreimal zu hoch, und jeder
    // Lesefehler zu viel im Modell fehlt beim fremden Anteil (QC_WGS_THIRD_ALLELE=0: wie bis 0.2.0).
    let keep_third = std::env::var("QC_WGS_THIRD_ALLELE").is_ok_and(|v| v == "0");
    let third = |i: usize| !keep_third && fp.counts[i].third_allele();
    let use_site = |i: usize| is_autosome(&fp.sites[i].contig) && !third(i) && !lost[i];
    let (mut other, mut all) = (0u64, 0u64);
    for (i, c) in fp.counts.iter().enumerate() {
        if use_site(i) && c.depth() <= max_depth {
            other += c.other as u64;
            all += (c.depth() + c.other) as u64;
        }
    }
    let err = if all == 0 {
        FP_ERR_MIN
    } else {
        (other as f64 / all as f64 / 2.0).max(FP_ERR_MIN)
    };
    let plain = contamination(&fp.counts, |i| fp.sites[i].af, use_site, err, max_depth);
    let mixed_af = |i: usize| -> f64 {
        let f = &fp.sites[i].pop_af;
        if f.len() != weights.len() {
            return fp.sites[i].af;
        }
        f.iter().zip(&weights).map(|(p, w)| p * w).sum()
    };
    let adjusted = contamination(&fp.counts, mixed_af, use_site, err, max_depth);
    // eigene Herkunft für beide Personen (QC_WGS_FOREIGN_ANCESTRY=0: eine gemeinsame, wie bis 0.2.0)
    let two = if std::env::var("QC_WGS_FOREIGN_ANCESTRY").is_ok_and(|v| v == "0") {
        None
    } else {
        crate::fingerprint::foreign_mixture(fp, use_site, err, max_depth, &weights, &adjusted)
    };
    let clear = |t: &crate::fingerprint::Mixture| t.log_lik - adjusted.log_lik >= FP_ORIGIN_GAIN;
    // Fremde DNA von Verwandten teilt Allele mit der Probe und fällt sonst zu niedrig aus
    // (QC_WGS_RELATIVES=0: nicht prüfen, wie bis 0.2.0).
    let relative = if adjusted.alpha <= 0.0 || std::env::var("QC_WGS_RELATIVES").is_ok_and(|v| v == "0") {
        None
    } else {
        [("elternteil_oder_kind", PARENT_CHILD), ("geschwister", SIBLINGS)]
            .map(|(name, kin)| (name, contamination_by(kin, &fp.counts, mixed_af, use_site, err, max_depth)))
            .into_iter()
            .max_by(|a, b| a.1.log_lik.total_cmp(&b.1.log_lik))
    };
    let unrelated = two.as_ref().map_or(adjusted.log_lik, |t| t.log_lik.max(adjusted.log_lik));
    let relative = relative.map(|(name, c)| (name, c.log_lik - unrelated, c));
    let found = relative.as_ref().filter(|r| r.1 >= FP_RELATIVE_GAIN);
    let (share, range) = match &two {
        _ if found.is_some() => found.map(|r| (r.2.alpha, r.2.range)).unwrap_or_default(),
        Some(t) if clear(t) => (t.alpha, t.range),
        // Unentschieden zwischen beiden Rechnungen: Der Bereich umfasst beide.
        Some(t) if t.log_lik - adjusted.log_lik >= 1.92 => (adjusted.alpha, (adjusted.range.0.min(t.range.0), adjusted.range.1.max(t.range.1))),
        _ => (adjusted.alpha, adjusted.range),
    };
    let widened = |r: (f64, f64)| json!([round_to(r.0 * (1.0 - FP_MODEL_ERROR), 5), round_to((r.1 * (1.0 + FP_MODEL_ERROR)).min(0.5), 5)]);
    let cont = |c: &crate::fingerprint::Contamination| {
        json!({
            "anteil": round_to(c.alpha, 5),
            "log_likelihood_abstand": round_to(c.log_lik - c.log_lik_zero, 2),
            "stellen": c.sites,
        })
    };
    json!({
        "verfahren": "Allele an festen gnomAD-v4.1-Stellen (MAPQ ab 20, Basenqualität ab 20, ohne Duplikate, je Fragment einmal); Genotyp nur bei eindeutiger Zählung, fremde DNA wie VerifyBamID (FREEMIX), Herkunft als überwachte Mischung",
        "quelle": "gnomAD v4.1 Genome (CC0): häufige SNVs außerhalb von Wiederholungen und Segmentduplikationen",
        "stellen": n,
        "mindesttiefe": FP_MIN_DEPTH,
        "mediantiefe": median,
        "genotypen": fp.genotype_string(FP_MIN_DEPTH),
        "tafel": crate::fingerprint::PANEL_ID,
        "autosomen": { "bestimmt": auto_called, "gemischt_anteil": ratio(auto_het, auto_called) },
        "x": { "bestimmt": x_called, "gemischt_anteil": ratio(x_het, x_called) },
        "herkunft": fp.populations.iter().zip(&weights)
            .map(|(p, w)| json!({ "population": p, "anteil": round_to(*w, 4) }))
            .collect::<Vec<_>>(),
        "verunreinigung": {
            "anteil": round_to(share, 5),
            "bereich": widened(range),
            "verwandte": relative.as_ref().map(|(name, gain, c)| json!({
                "deutung": if found.is_some() { "erkannt" } else if *gain > FP_RELATIVE_OUT { "moeglich" } else { "ausgeschlossen" },
                "art": name,
                "anteil": round_to(c.alpha, 5),
                "bereich": widened(c.range),
                "log_likelihood_gewinn": round_to(*gain, 2),
            })),
            "mit_zwei_herkuenften": two.as_ref().map(|t| {
                let gain = t.log_lik - adjusted.log_lik;
                json!({
                    "anteil": round_to(t.alpha, 5),
                    "log_likelihood_gewinn": round_to(gain, 2),
                    "herkunft_fremd": (clear(t) && found.is_none()).then(|| {
                        fp.populations.iter().zip(&t.foreign)
                            .map(|(p, w)| json!({ "population": p, "anteil": round_to(*w, 4) }))
                            .collect::<Vec<_>>()
                    }),
                })
            }),
            "an_herkunft_angepasst": cont(&adjusted),
            "mit_gesamtfrequenz": cont(&plain),
            "lesefehler": round_to(err, 6),
            "hoechsttiefe": max_depth,
        },
    })
}

/// Wie oft derselbe Read vorkommt, und die häufigen Sequenzen (`crate::repeats`).
fn repeats_json(r: &crate::repeats::Repeats, frequent: &[crate::repeats::Frequent]) -> Value {
    use crate::repeats::{FREQUENT, LEVELS, PREFIX, letters, source};
    let Some(l) = r.levels(frequent) else { return Value::Null };
    json!({
        "reads": r.reads,
        "verglichene_basen": PREFIX,
        "vollstaendig_gezaehlt": l.exact,
        "verbleibend_anteil": round_to(l.remaining, 6),
        "stufen": LEVELS.iter().zip(l.reads).map(|(from, x)| json!([from, round_to(x, 6)])).collect::<Vec<_>>(),
        "haeufig_ab_anteil": FREQUENT,
        "haeufig": frequent.iter().map(|f| {
            let seq = letters(f.key);
            json!({ "anteil": round_to(f.share, 6), "herkunft": source(&seq), "sequenz": seq })
        }).collect::<Vec<_>>(),
    })
}

/// Zyklen je Fach der Kacheln und kleinste Zahl Basen, ab der ein Fach zählt: Bei 400 Basen mit
/// einer Streuung um 8 liegt der Fehler des Mittels bei 0,4, weit unter der Warnschwelle 2.
const TILE_CYCLES: usize = 5;
const TILE_MIN_BASES: u64 = 400;

/// Je Kachel die mittlere Qualität und die größte Abweichung nach unten von allen Kacheln im
/// selben Zyklusbereich. `null` ohne Kacheln in den Namen.
fn tiles_json(r: &crate::repeats::Repeats) -> Value {
    if r.tiles.is_empty() {
        return Value::Null;
    }
    let sums = |t: &crate::repeats::Tile| -> Vec<(u64, u64)> {
        t.cycles.chunks(TILE_CYCLES).map(|c| c.iter().fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1))).collect()
    };
    let mut all: Vec<(u64, u64)> = Vec::new();
    for t in r.tiles.values() {
        for (i, (q, n)) in sums(t).into_iter().enumerate() {
            if i == all.len() {
                all.push((0, 0));
            }
            all[i].0 += q;
            all[i].1 += n;
        }
    }
    let mean = |x: (u64, u64)| x.0 as f64 / x.1 as f64;
    let mut worst: Option<f64> = None;
    let rows: Vec<Value> = r
        .tiles
        .iter()
        .map(|((lane, tile), t)| {
            let low = sums(t)
                .into_iter()
                .zip(&all)
                .enumerate()
                .filter(|(_, (x, _))| x.1 >= TILE_MIN_BASES)
                .map(|(i, (x, a))| (mean(x) - mean(*a), i))
                .min_by(|a, b| a.0.total_cmp(&b.0));
            if let Some((d, _)) = low {
                worst = Some(worst.map_or(d, |w: f64| w.min(d)));
            }
            let total = t.cycles.iter().fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
            json!([lane, tile, t.reads, round_to(mean(total), 3), low.map(|x| round_to(x.0, 3)), low.map(|x| x.1 * TILE_CYCLES + 1)])
        })
        .collect();
    json!({
        "stichprobe_ein_read_von": crate::repeats::TILE_SAMPLE,
        "zyklen_je_fach": TILE_CYCLES,
        "groesste_abweichung": worst.map(|w| round_to(w, 3)),
        "spalten": ["spur", "kachel", "reads", "q_mittel", "groesste_abweichung", "ab_zyklus"],
        "kacheln": rows,
    })
}

/// Abweichung der GC-Verteilung von einer Normalverteilung um ihren Gipfel, als Anteil der Reads
/// (Rechnung wie FastQC, Modul Per sequence GC content).
fn gc_deviation(gc: &[f64]) -> Option<f64> {
    let total: f64 = gc.iter().sum();
    if total < 2.0 {
        return None;
    }
    let top = gc.iter().copied().fold(0.0, f64::max);
    let first = gc.iter().position(|v| *v == top)?;
    // FastQC mittelt den Gipfel über die Nachbarn, die noch über 90 % seiner Höhe liegen
    let up = gc[first..].iter().take_while(|v| **v > 0.9 * top).count();
    let down = gc[..first].iter().rev().take_while(|v| **v > 0.9 * top).count();
    let mode = (first - down..first + up).map(|i| i as f64).sum::<f64>() / (up + down) as f64;
    let var = gc.iter().enumerate().map(|(i, v)| (i as f64 - mode).powi(2) * v).sum::<f64>() / (total - 1.0);
    if var <= 0.0 {
        return None;
    }
    let normal = |i: f64| (-(i - mode).powi(2) / (2.0 * var)).exp() / (2.0 * std::f64::consts::PI * var).sqrt();
    Some(gc.iter().enumerate().map(|(i, v)| (v / total - normal(i as f64)).abs()).sum())
}

/// Bewertung je Punkt mit den Grenzen von FastQC 0.12: `gut`, `auffaellig`, `schlecht` oder null
/// (nicht bestimmbar), dazu der Messwert, der entscheidet.
fn ratings_json(m: &crate::readqc::MateQc, repeats: &Value, tiles: &Value) -> Value {
    use crate::readqc::{ADAPTERS, MAX_CYCLE, MAX_QUAL};
    let w = MAX_QUAL + 1;
    let rate = |value: Option<f64>, warn: bool, fail: bool, warn_at: Value, fail_at: Value| {
        json!({
            "wert": value.map(|v| round_to(v, 5)),
            "bewertung": value.map(|_| if fail { "schlecht" } else if warn { "auffaellig" } else { "gut" }),
            "auffaellig": warn_at,
            "schlecht": fail_at,
        })
    };
    let above = |v: Option<f64>, warn: f64, fail: f64| {
        rate(v, v.is_some_and(|v| v > warn), v.is_some_and(|v| v > fail), json!(format!("> {warn}")), json!(format!("> {fail}")))
    };
    let below = |v: Option<f64>, warn: f64, fail: f64| {
        rate(v, v.is_some_and(|v| v < warn), v.is_some_and(|v| v < fail), json!(format!("< {warn}")), json!(format!("< {fail}")))
    };
    let most = |a: Option<f64>, b: f64| Some(a.map_or(b, |a| a.max(b)));
    let least = |a: Option<f64>, b: f64| Some(a.map_or(b, |a| a.min(b)));
    // Zyklen am Ende, die nur wenige Reads erreichen, sagen nichts aus
    let enough = (m.reads / 1000).max(1);
    let (mut lower, mut median, mut balance, mut n_share) = (None, None, None, None);
    for c in 0..m.cycles {
        let q = &m.qual[c * w..(c + 1) * w];
        if q.iter().sum::<u64>() >= enough {
            lower = quantile(q, 0.25).as_f64().map_or(lower, |x| least(lower, x));
            median = quantile(q, 0.5).as_f64().map_or(median, |x| least(median, x));
        }
        let b = &m.base[c * 5..c * 5 + 5];
        let called = b[..4].iter().sum::<u64>();
        if called >= enough {
            let d = |x: u64, y: u64| x.abs_diff(y) as f64 / called as f64;
            balance = most(balance, d(b[0], b[3]).max(d(b[1], b[2])));
        }
        if called + b[4] >= enough {
            n_share = most(n_share, b[4] as f64 / (called + b[4]) as f64);
        }
    }
    let usual = m.mean_qual.iter().enumerate().filter(|x| *x.1 > 0).max_by_key(|x| (x.1, std::cmp::Reverse(x.0))).map(|x| x.0 as f64);
    let adapter = (0..ADAPTERS.len()).map(|a| m.adapter[a * MAX_CYCLE..(a + 1) * MAX_CYCLE].iter().sum::<u64>()).max();
    let lengths = m.gc_by_len.len() as f64;
    json!({
        "qualitaet_unteres_viertel": below(lower, 10.0, 5.0),
        "qualitaet_median": below(median, 25.0, 20.0),
        "qualitaet_haeufigstes_mittel": below(usual, 27.0, 20.0),
        "qualitaet_je_kachel": below(tiles["groesste_abweichung"].as_f64(), -2.0, -5.0),
        "basen_je_zyklus": above(balance, 0.1, 0.2),
        "gc_verteilung": above(gc_deviation(&m.gc_percent()), 0.15, 0.3),
        "n_je_zyklus": above(n_share, 0.05, 0.2),
        "read_laengen": rate(Some(lengths), lengths > 1.0, m.gc_by_len.contains_key(&0), json!("> 1"), json!("0")),
        "wiederholte_reads": above(repeats["verbleibend_anteil"].as_f64().map(|x| 1.0 - x), 0.2, 0.5),
        "haeufige_sequenzen": above(repeats["haeufig"].as_array().map(|l| l.first().and_then(|f| f["anteil"].as_f64()).unwrap_or(0.0)), 0.001, 0.01),
        "adapter": above(adapter.filter(|_| m.reads > 0).map(|a| a as f64 / m.reads as f64), 0.05, 0.1),
    })
}

/// Lesequalität je Read eines Paars (FastQC-Teile und Telomere), siehe `crate::readqc`.
pub fn readqc_json(r: &crate::ReadQc) -> Value {
    use crate::readqc::{ADAPTERS, MAX_CYCLE, MAX_QUAL, TEL_K};
    let mates: Vec<Value> = r
        .mates
        .iter()
        .filter(|m| m.reads > 0)
        .map(|m| {
            let w = MAX_QUAL + 1;
            let cycles: Vec<Value> = (0..m.cycles)
                .map(|c| {
                    let h = &m.qual[c * w..(c + 1) * w];
                    let n: u64 = h.iter().sum();
                    let sum: u64 = h.iter().enumerate().map(|(q, k)| q as u64 * k).sum();
                    let b = &m.base[c * 5..c * 5 + 5];
                    let nb: u64 = b.iter().sum();
                    json!({
                        "basen": nb,
                        "q_mittel": if n > 0 { json!(sum as f64 / n as f64) } else { Value::Null },
                        "q_p10": quantile(h, 0.10),
                        "q_p25": quantile(h, 0.25),
                        "q_median": quantile(h, 0.50),
                        "q_p75": quantile(h, 0.75),
                        "q_p90": quantile(h, 0.90),
                        "a": share(b[0], nb), "c": share(b[1], nb), "g": share(b[2], nb),
                        "t": share(b[3], nb), "n": share(b[4], nb),
                    })
                })
                .collect();
            let adapters: Vec<Value> = ADAPTERS
                .iter()
                .enumerate()
                .map(|(a, (name, seq))| {
                    let first = &m.adapter[a * MAX_CYCLE..(a + 1) * MAX_CYCLE];
                    let mut run = 0u64;
                    let cumulative: Vec<Value> = first[..m.cycles]
                        .iter()
                        .map(|k| {
                            run += k;
                            share(run, m.reads)
                        })
                        .collect();
                    json!({
                        "name": name,
                        "anfang": String::from_utf8_lossy(&seq[..]),
                        "reads": first.iter().sum::<u64>(),
                        "anteil_bis_zyklus": cumulative,
                    })
                })
                .collect();
            let repeats = repeats_json(&m.repeats, &m.repeats.frequent());
            let tiles = tiles_json(&m.repeats);
            json!({
                "reads": m.reads,
                "basen": m.bases,
                "zyklen": m.cycles,
                "je_zyklus": cycles,
                "mittlere_qualitaet": sparse(&m.mean_qual),
                "gc_prozent": m.gc_percent().iter().map(|v| round_to(*v, 3)).collect::<Vec<f64>>(),
                "adapter": adapters,
                "telomer_wiederholungen": sparse(&m.telomere),
                "telomerisch_ab_k": m.telomeric(TEL_K),
                "gc_48_52": m.gc_48_52,
                "bewertung": ratings_json(m, &repeats, &tiles),
                "wiederholungen": repeats,
                "kacheln": tiles,
            })
        })
        .collect();
    json!({
        "quelle": "Reads, wie sie aus dem Sequenzierer kommen (FASTQ oder Hauptzeilen der BAM)",
        "reads": mates,
        "telomer": {
            "verfahren": "TelSeq (Ding et al. 2014)",
            "k": TEL_K,
            "laenge_kb": r.telomere_kb(TEL_K),
        },
    })
}

/// Faktendatei eines Laufs über FASTQ: nur die Lesequalität.
pub fn fastq_facts(paths: &[std::path::PathBuf], r: &crate::ReadQc) -> Value {
    let (mut bases, mut sum, mut q30) = (0u64, 0u64, 0u64);
    let w = crate::readqc::MAX_QUAL + 1;
    for m in &r.mates {
        for (i, n) in m.qual.iter().enumerate() {
            bases += n;
            sum += (i % w) as u64 * n;
            q30 += if i % w >= 30 { *n } else { 0 };
        }
    }
    json!({
        "schema": SCHEMA,
        "werkzeug": "qc-wgs",
        "version": env!("CARGO_PKG_VERSION"),
        "datei": { "fastq": paths.iter().map(|p| p.display().to_string()).collect::<Vec<_>>() },
        "qualitaet": {
            "basen": bases,
            "mittel": if bases > 0 { json!(sum as f64 / bases as f64) } else { Value::Null },
            "anteil_q30": share(q30, bases),
        },
        "lesequalitaet": readqc_json(r),
    })
}

fn summary_json(s: &HistSummary) -> Value {
    json!({ "n": s.n, "mittel": s.mean, "streuung": s.sd, "median": s.median, "p05": s.p05, "p95": s.p95 })
}

/// Felder einer Kopfzeile (`@RG`, `@PG`, `@HD`) als Objekt.
fn header_fields(line: &str) -> Value {
    let mut m = serde_json::Map::new();
    for f in line.split('\t').skip(1) {
        if let Some((k, v)) = f.split_once(':') {
            m.insert(k.to_string(), json!(v));
        }
    }
    Value::Object(m)
}

/// Liest die Ereignisse des letzten Laufs aus einem Lauf-Protokoll `genome.log.v1`.
pub fn read_log(path: &Path) -> Vec<Value> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let events: Vec<Value> = text
        .lines()
        .filter_map(|l| serde_json::from_str::<Value>(l).ok())
        .collect();
    // Nur der letzte Lauf zählt: ab dem letzten LAUF.START.
    let start = events
        .iter()
        .rposition(|e| e["code"] == "LAUF.START")
        .unwrap_or(0);
    events[start..].to_vec()
}

fn last_event<'a>(events: &'a [Value], code: &str) -> Option<&'a Value> {
    events.iter().rev().find(|e| e["code"] == code)
}

/// Abdeckung der Autosomen je Fragment: wo sich die beiden Reads eines Paars überlappen, zählt das
/// Fragment einmal (wie mosdepth).
pub fn fragments_json(qc: &BamQc, d: &crate::depth::Depth) -> Value {
    let mut hist = vec![0u64; crate::qc::MAX_DEPTH + 1];
    let (mut bases, mut length) = (0u64, 0u64);
    for (c, q) in d.contigs.iter().zip(&qc.contigs) {
        if q.autosome {
            bases += c.bases;
            length += c.length;
            for (d, n) in c.hist.iter().enumerate() {
                hist[d.min(crate::qc::MAX_DEPTH)] += n;
            }
        }
    }
    let s = BamQc::summary(&hist);
    let at_least = |t: usize| share(hist[t..].iter().sum(), s.n);
    json!({
        "mittel": if length > 0 { bases as f64 / length as f64 } else { 0.0 },
        "median": s.median,
        "anteil_ab": { "1": at_least(1), "10": at_least(10), "20": at_least(20), "30": at_least(30) },
        "ueberlappende_basen": d.overlap_bases,
        "davon_nicht_richtiges_paar": d.overlap_not_proper,
    })
}

/// Zählung nach Flags als JSON.
fn flag_counts_json(c: &crate::Counts) -> serde_json::Value {
    let share = |part: u64, whole: u64| {
        if whole > 0 {
            json!(part as f64 / whole as f64)
        } else {
            json!(null)
        }
    };
    json!({
        "gesamt": c.total,
        "hauptzeilen": c.primary,
        "sekundaer": c.secondary,
        "ergaenzend": c.supplementary,
        "duplikate": c.duplicates,
        "duplikate_hauptzeilen": c.primary_duplicates,
        "mit_ort": c.mapped,
        "anteil_mit_ort": share(c.mapped, c.total),
        "hauptzeilen_mit_ort": c.primary_mapped,
        "anteil_hauptzeilen_mit_ort": share(c.primary_mapped, c.primary),
        "aus_paaren": c.paired,
        "read1": c.read1,
        "read2": c.read2,
        "richtiges_paar": c.properly_paired,
        "anteil_richtiges_paar": share(c.properly_paired, c.paired),
        "beide_mit_ort": c.both_mapped,
        "nur_selbst_mit_ort": c.singletons,
        "anteil_nur_selbst_mit_ort": share(c.singletons, c.paired),
        "partner_auf_anderem_contig": c.mate_on_other_contig,
        "partner_auf_anderem_contig_mapq5": c.mate_on_other_contig_mapq5,
    })
}


/// Faktendatei aus Zählung, Kopf und Protokoll.
pub fn facts(
    bam: &Path,
    header_text: &str,
    qc: &BamQc,
    depth: Option<&crate::depth::Depth>,
    build: Option<crate::fingerprint::Build>,
    events: &[Value],
) -> Value {
    let flag_counts = flag_counts_json;
    let size = |p: &Path| std::fs::metadata(p).map(|m| m.len()).ok();
    let mut bai = bam.as_os_str().to_owned();
    bai.push(".bai");
    let bai = std::path::PathBuf::from(bai);

    // Kopf.
    let mut hd = Value::Null;
    let (mut read_groups, mut programs, mut comments) = (Vec::new(), Vec::new(), 0u64);
    for line in header_text.lines() {
        if line.starts_with("@HD") {
            hd = header_fields(line);
        } else if line.starts_with("@RG") {
            read_groups.push(header_fields(line));
        } else if line.starts_with("@PG") {
            programs.push(header_fields(line));
        } else if line.starts_with("@CO") {
            comments += 1;
        }
    }
    let mut groups: Vec<(&str, u64, u64)> = Vec::new();
    for c in &qc.contigs {
        let g = contig_group(&c.name);
        match groups.iter_mut().find(|x| x.0 == g) {
            Some(x) => {
                x.1 += 1;
                x.2 += c.length;
            }
            None => groups.push((g, 1, c.length)),
        }
    }

    // Abdeckung.
    let auto_len: u64 = qc
        .contigs
        .iter()
        .filter(|c| c.autosome)
        .map(|c| c.length)
        .sum();
    let auto_bases: u64 = qc
        .contigs
        .iter()
        .filter(|c| c.autosome)
        .map(|c| c.bases)
        .sum();
    let auto_mean = if auto_len > 0 {
        auto_bases as f64 / auto_len as f64
    } else {
        0.0
    };
    let depth_sum = BamQc::summary(&qc.depth_autosomes);
    let at_least = |t: usize| -> Value {
        share(
            qc.depth_autosomes[t.min(qc.depth_autosomes.len() - 1)..]
                .iter()
                .sum(),
            depth_sum.n,
        )
    };
    let mean_of = |name: &str| -> Option<f64> {
        qc.contigs
            .iter()
            .find(|c| c.name == name || c.name == format!("chr{name}"))
            .filter(|c| c.length > 0)
            .map(|c| c.bases as f64 / c.length as f64)
    };
    // Mittlere Abdeckung (Kennzahl) und übliche Abdeckung (daraus die Deutung), siehe `crate::sex`.
    let ratio = |v: f64| (auto_mean > 0.0).then_some(v / auto_mean);
    let x = mean_of("X").and_then(ratio);
    let y = mean_of("Y").and_then(ratio);
    let bins_of = |name: &str| qc.contigs.iter().find(|c| c.name == name || c.name == format!("chr{name}")).map(|c| &c.bins[..]);
    let usual = bins_of("X").zip(bins_of("Y")).and_then(|(x, y)| crate::sex::ratios(qc.contigs.iter().filter(|c| c.autosome).map(|c| &c.bins[..]), x, y));
    let sex = if std::env::var("QC_WGS_SEX").is_ok_and(|v| v == "0") {
        x.zip(y).map_or("unbekannt", |(x, y)| crate::sex::call_by_mean(x, y))
    } else {
        usual.map_or("unbekannt", crate::sex::call)
    };
    let contigs: Vec<Value> = qc
        .contigs
        .iter()
        .map(|c| {
            let g = contig_group(&c.name);
            let main = matches!(g, "autosom" | "geschlecht" | "mito");
            let mut v = json!({
                "name": c.name,
                "gruppe": g,
                "laenge": c.length,
                "reads": c.reads,
                "duplikate": c.duplicates,
                "basen": c.bases,
                "mittel": if c.length > 0 { c.bases as f64 / c.length as f64 } else { 0.0 },
                "stellen_ab": c.covered,
                "mapq_mittel": if c.mapq_reads > 0 { json!(c.mapq_sum as f64 / c.mapq_reads as f64) } else { Value::Null },
            });
            if main {
                v["faecher"] = json!(c.bins);
                v["faecher_reads"] = json!(c.bin_reads);
                v["faecher_duplikate"] = json!(c.bin_dups);
                v["faecher_mapq0"] = json!(c.bin_mapq0);
                v["verteilung"] = sparse(&c.depth_hist);
            }
            v
        })
        .collect();

    // Tags.
    let mut tags: Vec<(String, u64)> = qc
        .tags
        .iter()
        .enumerate()
        .filter(|(_, n)| **n > 0)
        .map(|(i, n)| {
            let t = BamQc::tag_name(i);
            (String::from_utf8_lossy(&t).into_owned(), *n)
        })
        .collect();
    tags.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));

    // Lauf aus dem Protokoll.
    let lauf = match last_event(events, "FQ2BAM.FERTIG") {
        Some(done) => {
            let start = last_event(events, "LAUF.START");
            let adapters: Vec<Value> = events
                .iter()
                .filter(|e| e["code"] == "TRIM.ADAPTER")
                .map(|e| e["fields"].clone())
                .collect();
            json!({
                "werkzeug": done["tool"],
                "version": done["version"],
                "lauf": done["run"],
                "ende": done["time"],
                "beginn": start.map(|s| s["time"].clone()),
                "befehl": start.map(|s| s["fields"]["befehl"].clone()),
                "parameter": start.map(|s| s["fields"]["parameter"].clone()),
                "system": start.map(|s| json!({
                    "system": s["fields"]["system"],
                    "architektur": s["fields"]["architektur"],
                    "kerne": s["fields"]["kerne"],
                })),
                "ergebnis": done["fields"],
                "adapter": adapters,
                "polyg": last_event(events, "TRIM.POLYG").map(|e| e["fields"].clone()),
                "speicherplan": last_event(events, "FQ2BAM.SPEICHERPLAN").map(|e| e["fields"].clone()),
                "ausrichten": last_event(events, "ALIGN.FERTIG").map(|e| e["fields"].clone()),
            })
        }
        None => Value::Null,
    };

    let mapq_total: u64 = qc.mapq.iter().sum();
    let mut f = json!({
        "schema": SCHEMA,
        "werkzeug": "qc-wgs",
        "version": env!("CARGO_PKG_VERSION"),
        "datei": {
            "bam": bam.display().to_string(),
            "bytes": size(bam),
            "bai": if bai.exists() { json!(bai.display().to_string()) } else { Value::Null },
            "bai_bytes": size(&bai),
        },
        "kopf": {
            "hd": hd,
            "contigs": qc.contigs.len(),
            "laenge": qc.contigs.iter().map(|c| c.length).sum::<u64>(),
            "gruppen": groups.iter().map(|(g, n, l)| json!({ "gruppe": g, "contigs": n, "laenge": l })).collect::<Vec<_>>(),
            "lesegruppen": read_groups,
            "programme": programs,
            "kommentare": comments,
        },
        "saetze": {
            "gesamt": qc.records,
            "bestanden": flag_counts(&qc.flags.passed),
            "nicht_bestanden": flag_counts(&qc.flags.failed),
            "hauptzeilen_ohne_ort": qc.unmapped,
        },
        "tags": tags.iter().map(|(t, n)| json!({ "tag": t, "saetze": n })).collect::<Vec<_>>(),
        "mapq": {
            "verteilung": sparse(&qc.mapq),
            "reads": mapq_total,
            "anteil_ab_20": share(qc.mapq[20..].iter().sum(), mapq_total),
            "anteil_0": share(qc.mapq[0], mapq_total),
            "anteil_60": share(qc.mapq[60], mapq_total),
        },
        "insertgroesse": {
            "kennzahlen": summary_json(&BamQc::summary(&qc.insert[..crate::qc::MAX_INSERT])),
            "ueber_max": qc.insert[crate::qc::MAX_INSERT],
            "max": crate::qc::MAX_INSERT,
            "verteilung": sparse(&qc.insert),
        },
        "read_laenge": {
            "kennzahlen": summary_json(&BamQc::summary(&qc.read_length)),
            "verteilung": sparse(&qc.read_length),
        },
        "qualitaet": {
            "basen": qc.quality_bases,
            "mittel": if qc.quality_bases > 0 { json!(qc.quality_sum as f64 / qc.quality_bases as f64) } else { Value::Null },
            "anteil_q30": share(qc.q30_bases, qc.quality_bases),
        },
        "fehler": {
            "ausgerichtete_basen": qc.aligned_bases,
            "fehlpaarungen": qc.mismatches,
            "rate": share(qc.mismatches, qc.nm_aligned_bases),
            "nm_summe": qc.nm_sum,
            "rate_wie_samtools": share(qc.nm_sum, qc.nm_query_bases),
            "saetze_mit_nm": qc.nm_records,
            "insertierte_basen": qc.inserted_bases,
            "deletierte_basen": qc.deleted_bases,
            "soft_clip_basen": qc.soft_clipped_bases,
        },
        "abdeckung": {
            "autosomen": {
                "laenge": auto_len,
                "mittel": auto_mean,
                "median": depth_sum.median,
                "p05": depth_sum.p05,
                "p95": depth_sum.p95,
                "anteil_ab": { "1": at_least(1), "10": at_least(10), "20": at_least(20), "30": at_least(30) },
                "verteilung": sparse(&qc.depth_autosomes),
                "max": crate::qc::MAX_DEPTH,
            },
            "fach_basen": crate::qc::BIN,
            "schwellen": crate::qc::DEPTH_STEPS,
            "geschlecht": { "x_zu_autosomen": x, "y_zu_autosomen": y, "x_ueblich": usual.map(|u| u.x), "y_ueblich": usual.map(|u| u.y), "deutung": sex },
            "gekuerzte_stuecke": qc.clipped_blocks,
            "contigs": contigs,
        },
        "lauf": lauf,
        "referenz": build.map(|b| b.name()),
    });
    if let Some(d) = depth {
        f["abdeckung"]["fragmente"] = fragments_json(qc, d);
    }
    if let Some(r) = qc.reads.as_deref() {
        f["lesequalitaet"] = readqc_json(r);
    }
    if let Some(fp) = qc.fingerprint.as_deref() {
        f["fingerabdruck"] = fingerprint_json(fp);
    }
    f
}

/// Die Faktendatei in der gemeinsamen Hülle von Genome (`schema`, `tool`, `version`, `result`);
/// Schema und Version stehen nur in der Hülle.
pub fn envelope(facts: &Value) -> Value {
    let mut result = facts.clone();
    let mut tool = json!("qc-wgs");
    let mut version = json!(env!("CARGO_PKG_VERSION"));
    if let Some(o) = result.as_object_mut() {
        o.remove("schema");
        tool = o.remove("werkzeug").unwrap_or(tool);
        version = o.remove("version").unwrap_or(version);
    }
    json!({ "schema": SCHEMA, "tool": tool, "version": version, "result": result })
}

/// Liest eine Faktendatei von qc-wgs oder `genome fq2bam` zurück.
pub fn from_envelope(v: &Value) -> Option<Value> {
    if v["schema"] != SCHEMA || !v["result"].is_object() {
        return None;
    }
    let mut f = v["result"].clone();
    f["schema"] = json!(SCHEMA);
    f["werkzeug"] = v["tool"].clone();
    f["version"] = v["version"].clone();
    Some(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faktendatei_hat_die_gemeinsame_huelle() {
        let facts = json!({ "schema": SCHEMA, "werkzeug": "qc-wgs", "version": "x", "saetze": { "gesamt": 3 } });
        let v = envelope(&facts);
        assert_eq!(from_envelope(&v).unwrap(), facts);
        assert_eq!(v["schema"], SCHEMA);
        assert_eq!(v["tool"], "qc-wgs");
        assert_eq!(v["result"]["saetze"]["gesamt"], 3);
        assert!(v["result"]["schema"].is_null() && v["result"]["version"].is_null());
    }

    #[test]
    fn contig_gruppen() {
        assert_eq!(contig_group("chr1"), "autosom");
        assert_eq!(contig_group("chrX"), "geschlecht");
        assert_eq!(contig_group("chrM"), "mito");
        assert_eq!(contig_group("chrUn_JTFH01000001v1_decoy"), "decoy");
        assert_eq!(contig_group("chr6_GL000250v2_alt"), "alt");
        assert_eq!(contig_group("HLA-A*01:01:01:01"), "hla");
        assert_eq!(contig_group("chrEBV"), "ebv");
        assert_eq!(contig_group("chr1_KI270706v1_random"), "unplatziert");
        assert_eq!(contig_group("chrUn_GL000220v1"), "unplatziert");
    }

}
