//! `PREFIX.report.json`: the report part of a run (schema `genome.report.v1`). It holds the
//! presentation of the result, derived only from the facts file: head, key findings, tables, run
//! quality, method, limits and references. Texts are message keys with arguments; the messages in
//! German and English (Fluent syntax) travel in the part, so either language can be set without a
//! new run. The overall report of Genome assembles such parts and computes nothing itself.
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "genome.report.v1";
pub const REPO: &str = "https://github.com/pjlabsdev/qc-wgs";

/// limits of the run quality; each is named in the report next to its value
pub const MIN_COVERAGE: f64 = 20.0;
pub const MIN_MAPPED: f64 = 0.95;
pub const MAX_DUPLICATES: f64 = 0.20;
pub const MAX_FOREIGN: f64 = 0.02;
pub const MIN_Q30: f64 = 0.80;
/// from this share on (%) the report says what it would be from a close relative
pub const SHOW_RELATIVE: f64 = 0.5;
/// fewest fingerprint sites and median depth for a statement on foreign DNA and ancestry
pub const MIN_SITES: u64 = 5000;
pub const MIN_SITE_DEPTH: u64 = 10;

/// (key, German, English); `{ $name }` is an argument
const MSG: &[(&str, &str, &str)] = &[
    ("title", "Qualität der Probe und der Sequenzierung", "Quality of the sample and the sequencing"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt.", "Research use only (RUO). Not a medical device."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-meaning", "Bedeutung", "Meaning"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("coverage", "Mittlere Abdeckung der Autosomen: { $mean }x; { $p20 } % der Stellen haben mindestens 20x", "Mean coverage of the autosomes: { $mean }x; { $p20 } % of the positions have at least 20x"),
    ("mapped", "{ $share } % der Reads haben einen Ort im Referenzgenom", "{ $share } % of the reads are placed on the reference genome"),
    ("duplicates", "{ $share } % der Reads sind Duplikate", "{ $share } % of the reads are duplicates"),
    ("duplicates-none", "In der Datei ist kein Duplikat markiert; vermutlich wurden sie nie gesucht", "No duplicate is marked in the file; they were probably never searched for"),
    ("sex", "Die Abdeckung von X und Y passt zu { $sex } (X { $x }, Y { $y } im Verhältnis zu den Autosomen)", "The coverage of X and Y fits { $sex } (X { $x }, Y { $y } relative to the autosomes)"),
    ("sex-unclear", "Die Abdeckung von X und Y passt weder zu XX noch zu XY (X { $x }, Y { $y } im Verhältnis zu den Autosomen)", "The coverage of X and Y fits neither XX nor XY (X { $x }, Y { $y } relative to the autosomes)"),
    ("sex-none", "Geschlechtschromosomen nicht bestimmbar: Die Reads decken die Autosomen nicht oder nur in Ausschnitten ab", "Sex chromosomes cannot be determined: the reads cover the autosomes not at all or only in parts"),
    ("foreign", "Geschätzter Anteil fremder DNA: { $share } % ({ $sites } Stellen)", "Estimated share of foreign DNA: { $share } % ({ $sites } sites)"),
    ("foreign-range", "Geschätzter Anteil fremder DNA: { $share } % (wahrscheinlich { $from } bis { $to } %; { $sites } Stellen)", "Estimated share of foreign DNA: { $share } % (probably { $from } to { $to } %; { $sites } sites)"),
    ("foreign-relative", "Die fremde DNA stammt wahrscheinlich von einem nahen Verwandten (Elternteil, Kind oder Geschwister)", "The foreign DNA probably comes from a close relative (parent, child or sibling)"),
    ("foreign-if-relative", "Stammt die fremde DNA von Elternteil, Kind oder Geschwistern, sind es etwa { $share } % ({ $from } bis { $to } %)", "If the foreign DNA comes from a parent, child or sibling, it is about { $share } % ({ $from } to { $to } %)"),
    ("foreign-none", "Fremde DNA nicht bestimmbar: zu wenige Stellen mit genug Reads ({ $sites })", "Foreign DNA cannot be determined: too few sites with enough reads ({ $sites })"),
    ("ancestry", "Genetische Ähnlichkeit zu den Vergleichsgruppen: { $list }", "Genetic similarity to the reference groups: { $list }"),
    ("ancestry-none", "Herkunft nicht bestimmbar: zu wenige Stellen mit genug Reads", "Ancestry cannot be determined: too few sites with enough reads"),
    ("panel-none", "Fremde DNA und Herkunft nicht bestimmt: Das Referenzgenom ist weder GRCh38 noch GRCh37", "Foreign DNA and ancestry not determined: the reference genome is neither GRCh38 nor GRCh37"),
    ("read-quality", "{ $q30 } % der Basen haben eine Qualität von mindestens Q30", "{ $q30 } % of the bases have a quality of at least Q30"),
    ("telomere-none", "Telomerlänge nicht bestimmbar: Die Reads decken nur Ausschnitte des Genoms ab", "Telomere length cannot be determined: the reads cover only parts of the genome"),
    ("telomere", "Geschätzte Telomerlänge: { $kb } kb (nur zum Vergleich zwischen Proben gleicher Machart)", "Estimated telomere length: { $kb } kb (only to compare samples made the same way)"),
    ("pop-afr", "Afrika", "African"),
    ("pop-amr", "Amerika (gemischt)", "admixed American"),
    ("pop-eas", "Ostasien", "East Asian"),
    ("pop-nfe", "Europa ohne Finnland", "non-Finnish European"),
    ("pop-sas", "Südasien", "South Asian"),
    ("table-counts", "Kennzahlen", "Key figures"),
    ("table-chrom", "Abdeckung je Chromosom", "Coverage per chromosome"),
    ("table-ancestry", "Ähnlichkeit zu den Vergleichsgruppen", "Similarity to the reference groups"),
    ("col-measure", "Kennzahl", "Measure"),
    ("col-value", "Wert", "Value"),
    ("col-chrom", "Chromosom", "Chromosome"),
    ("col-mean", "Mittlere Abdeckung", "Mean coverage"),
    ("col-p20", "Stellen ab 20x (%)", "Positions from 20x (%)"),
    ("col-reads", "Reads", "Reads"),
    ("col-group", "Gruppe", "Group"),
    ("col-share", "Anteil (%)", "Share (%)"),
    ("m-reads", "Reads", "Reads"),
    ("m-length", "Read-Länge (Median)", "Read length (median)"),
    ("m-insert", "Insertgröße (Median)", "Insert size (median)"),
    ("m-paired", "richtige Paare (%)", "properly paired (%)"),
    ("m-mismatch", "Fehlpaarungen je Base (%)", "Mismatches per base (%)"),
    ("m-mapq0", "Reads mit MAPQ 0 (%)", "Reads with MAPQ 0 (%)"),
    ("m-fragment", "Abdeckung je Fragment (Überlappung der Paare einmal gezählt)", "Coverage per fragment (overlap of the pairs counted once)"),
    ("m-build", "Referenzgenom", "Reference genome"),
    ("qc-coverage", "Mittlere Abdeckung der Autosomen", "Mean coverage of the autosomes"),
    ("qc-coverage-req", "mindestens { $x }x", "at least { $x }x"),
    ("qc-mapped", "Reads mit Ort (%)", "Reads placed (%)"),
    ("qc-least", "mindestens { $x } %", "at least { $x } %"),
    ("qc-duplicates", "Duplikate (%)", "Duplicates (%)"),
    ("qc-most", "höchstens { $x } %", "at most { $x } %"),
    ("qc-foreign", "Fremde DNA (%)", "Foreign DNA (%)"),
    ("qc-below", "unter { $x } %", "below { $x } %"),
    ("qc-q30", "Basen ab Q30 (%)", "Bases from Q30 (%)"),
    ("mean-relative", "Stammt die fremde DNA von einem nahen Verwandten, liegt ihr Anteil bei { $x } % oder darüber, und falsche heterozygote Varianten sind möglich.", "If the foreign DNA comes from a close relative, its share is { $x } % or more, and false heterozygous variants are possible."),
    ("mean-foreign", "Ab etwa 2 % fremder DNA entstehen falsche heterozygote Varianten. Mögliche Ursachen sind Vermischung im Labor oder eine Transplantation oder Transfusion.", "From about 2 % foreign DNA on, false heterozygous variants appear. Possible causes are mixing in the laboratory, or a transplant or transfusion."),
    ("mean-coverage", "Unter 20x fehlen heterozygote Varianten merklich häufiger.", "Below 20x, heterozygous variants are missed noticeably more often."),
    ("mean-good", "Die geprüften Kennzahlen liegen im üblichen Bereich für die Auswertung eines ganzen Genoms.", "The checked figures lie in the usual range for the analysis of a whole genome."),
    ("method-text", "qc-wgs zählt in einem Durchlauf: Reads nach Art (wie samtools flagstat), Abdeckung je Stelle und je Fragment (wie mosdepth), Lesequalität (wie FastQC), Telomer-Wiederholungen (TelSeq) und die Allele an { $sites } häufigen SNVs aus gnomAD v4.1. Aus diesen Stellen kommen der Fingerabdruck, die Herkunft und der Anteil fremder DNA (Modell von VerifyBamID).", "qc-wgs counts in one pass: reads by kind (like samtools flagstat), coverage per position and per fragment (like mosdepth), read quality (like FastQC), telomere repeats (TelSeq) and the alleles at { $sites } common SNVs from gnomAD v4.1. The fingerprint, the ancestry and the share of foreign DNA (model of VerifyBamID) come from these sites."),
    ("method-paper", "Software: { $link }", "Software: { $link }"),
    ("limit-ancestry", "Die Ähnlichkeit zu Vergleichsgruppen ist eine Schätzung aus fünf festen Gruppen, keine Aussage über Abstammung oder Identität.", "The similarity to reference groups is an estimate from five fixed groups, not a statement on descent or identity."),
    ("limit-telomere", "Die Telomerlänge hängt von Read-Länge und Laborverfahren ab und ist kein Maß für das Alter.", "The telomere length depends on read length and laboratory method and is no measure of age."),
    ("limit-n", "Die Anteile der Stellen beziehen sich auf die ganze Länge der Chromosomen; Lücken der Referenz (N) zählen als nicht abgedeckt.", "The shares of positions refer to the whole length of the chromosomes; gaps of the reference (N) count as not covered."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().is_none_or(|m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    MSG.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// a message with its arguments, from the Fluent text of the part (one line per message); `de`:
/// numbers with a decimal comma
pub fn resolve(ftl: &str, t: &Value, de: bool) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(|x| x.to_string())) else {
        return format!("[{key}]");
    };
    for (k, v) in t["args"].as_object().into_iter().flatten() {
        let v = match v {
            Value::Object(_) => resolve(ftl, v, de),
            Value::String(x) => x.clone(),
            Value::Number(n) => {
                let x = n.as_f64().unwrap_or(0.0).to_string();
                if de { x.replace('.', ",") } else { x }
            }
            v => v.to_string(),
        };
        s = s.replace(&format!("{{ ${k} }}"), &v);
    }
    s
}

pub fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

fn round(x: f64, d: i32) -> f64 {
    let f = 10f64.powi(d);
    (x * f).round() / f
}

/// share as percent with `d` digits
fn percent(v: &Value, d: i32) -> Option<f64> {
    v.as_f64().map(|x| round(100.0 * x, d))
}

/// What the report part needs besides the facts.
pub struct Origin<'a> {
    pub sample: &'a str,
    /// name and content of the facts file
    pub file: &'a str,
    pub bytes: &'a [u8],
    pub inputs: Value,
    pub commit: &'a str,
    pub runtime: Option<f64>,
}

/// The report part from the facts (`crate::facts::facts`).
pub fn build(f: &Value, o: &Origin) -> Value {
    let source = |path: &str| json!({"file": o.file, "path": format!("result.{path}")});
    let mut findings: Vec<Value> = Vec::new();
    let mut quality: Vec<Value> = Vec::new();
    let mut counts: Vec<Value> = Vec::new();
    let mut results: Vec<Value> = Vec::new();
    let mut meaning: Vec<Value> = Vec::new();
    let mut add = |id: &str, text: Value, level: &str, path: &str| {
        findings.push(json!({"id": id, "text": text, "certainty": {"level": level}, "source": source(path)}));
    };
    let mut check = |id: &str, value: f64, ok: bool, requirement: Value| {
        quality.push(json!({"id": id, "label": tx(&format!("qc-{id}"), json!({})), "value": value, "ok": ok, "requirement": requirement}));
    };
    let mut count = |id: &str, v: Value| {
        if !v.is_null() {
            counts.push(json!([tx(id, json!({})), v]));
        }
    };

    let passed = &f["saetze"]["bestanden"];
    if passed.is_object() {
        let auto = &f["abdeckung"]["autosomen"];
        let mean = auto["mittel"].as_f64().unwrap_or(0.0);
        let p20 = percent(&auto["anteil_ab"]["20"], 1).unwrap_or(0.0);
        add("coverage", tx("coverage", json!({"mean": round(mean, 1), "p20": p20})), "certain", "abdeckung.autosomen");
        check("coverage", round(mean, 2), mean >= MIN_COVERAGE, tx("qc-coverage-req", json!({"x": MIN_COVERAGE})));
        if let Some(m) = percent(&passed["anteil_hauptzeilen_mit_ort"], 2) {
            add("mapped", tx("mapped", json!({"share": m})), "certain", "saetze.bestanden");
            check("mapped", m, m >= 100.0 * MIN_MAPPED, tx("qc-least", json!({"x": 100.0 * MIN_MAPPED})));
        }
        let (dup, primary) = (passed["duplikate_hauptzeilen"].as_f64().unwrap_or(0.0), passed["hauptzeilen"].as_f64().unwrap_or(0.0));
        if dup > 0.0 {
            let d = round(100.0 * dup / primary, 2);
            add("duplicates", tx("duplicates", json!({"share": d})), "certain", "saetze.bestanden");
            check("duplicates", d, d <= 100.0 * MAX_DUPLICATES, tx("qc-most", json!({"x": 100.0 * MAX_DUPLICATES})));
        } else {
            add("duplicates", tx("duplicates-none", json!({})), "none", "saetze.bestanden");
        }
        let sex = &f["abdeckung"]["geschlecht"];
        // results from before the usual coverage have only the mean
        let ratio = |k: &str, mean: &str| sex[k].as_f64().or(sex[mean].as_f64()).map(|v| json!(round(v, 2))).unwrap_or(json!("-"));
        let args = json!({"sex": sex["deutung"], "x": ratio("x_ueblich", "x_zu_autosomen"), "y": ratio("y_ueblich", "y_zu_autosomen")});
        match sex["deutung"].as_str() {
            Some("XX" | "XY") => add("sex", tx("sex", args), "certain", "abdeckung.geschlecht"),
            Some("unklar") => add("sex", tx("sex-unclear", args), "partial", "abdeckung.geschlecht"),
            _ => add("sex", tx("sex-none", json!({})), "none", "abdeckung.geschlecht"),
        }
        let fp = &f["fingerabdruck"];
        if fp.is_object() {
            let v = &fp["verunreinigung"];
            let sites = v["an_herkunft_angepasst"]["stellen"].as_u64().unwrap_or(0);
            let enough = sites >= MIN_SITES && fp["mediantiefe"].as_u64().unwrap_or(0) >= MIN_SITE_DEPTH;
            let some = sites >= MIN_SITES / 5;
            let level = if enough { "certain" } else { "partial" };
            if some {
                let share = percent(&v["anteil"], 2).unwrap_or(0.0);
                // results from before the range was given have none
                let text = match (percent(&v["bereich"][0], 2), percent(&v["bereich"][1], 2)) {
                    (Some(from), Some(to)) => tx("foreign-range", json!({"share": share, "from": from, "to": to, "sites": sites})),
                    _ => tx("foreign", json!({"share": share, "sites": sites})),
                };
                add("foreign-dna", text, level, "fingerabdruck.verunreinigung");
                let kin = &v["verwandte"];
                let of_kin = percent(&kin["anteil"], 2).unwrap_or(0.0);
                if kin["deutung"] == "erkannt" {
                    add("foreign-relative", tx("foreign-relative", json!({})), "partial", "fingerabdruck.verunreinigung.verwandte");
                } else if kin["deutung"] == "moeglich" && of_kin >= SHOW_RELATIVE {
                    let args = json!({"share": of_kin, "from": percent(&kin["bereich"][0], 2), "to": percent(&kin["bereich"][1], 2)});
                    add("foreign-relative", tx("foreign-if-relative", args), "partial", "fingerabdruck.verunreinigung.verwandte");
                    if share < 100.0 * MAX_FOREIGN && of_kin >= 100.0 * MAX_FOREIGN {
                        meaning.push(tx("mean-relative", json!({"x": 100.0 * MAX_FOREIGN})));
                    }
                }
                check("foreign", share, share < 100.0 * MAX_FOREIGN, tx("qc-below", json!({"x": 100.0 * MAX_FOREIGN})));
                if share >= 100.0 * MAX_FOREIGN {
                    meaning.push(tx("mean-foreign", json!({})));
                }
                let mut groups: Vec<(&str, f64)> = fp["herkunft"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|h| Some((h["population"].as_str()?, h["anteil"].as_f64()?)))
                    .collect();
                groups.sort_by(|a, b| b.1.total_cmp(&a.1));
                // the list is built in both languages through one message per group
                let text = |de: bool| {
                    let m = ftl(de);
                    let named: Vec<String> = groups
                        .iter()
                        .filter(|g| g.1 >= 0.05)
                        .map(|g| format!("{} {} %", resolve(&m, &json!({"key": format!("pop-{}", g.0)}), de), round(100.0 * g.1, 0)))
                        .collect();
                    named.join(", ")
                };
                let mut t = tx("ancestry", json!({"list": {"key": "ancestry-list"}}));
                t["lists"] = json!([text(true), text(false)]);
                add("ancestry", t, level, "fingerabdruck.herkunft");
                let rows: Vec<Value> = groups.iter().map(|g| json!([tx(&format!("pop-{}", g.0), json!({})), round(100.0 * g.1, 1)])).collect();
                results.push(json!({"id": "ancestry", "kind": "table", "title": tx("table-ancestry", json!({})), "columns": [tx("col-group", json!({})), tx("col-share", json!({}))], "rows": rows}));
            } else {
                add("foreign-dna", tx("foreign-none", json!({"sites": sites})), "none", "fingerabdruck.verunreinigung");
                add("ancestry", tx("ancestry-none", json!({})), "none", "fingerabdruck.herkunft");
            }
        } else if f["referenz"].is_null() {
            add("foreign-dna", tx("panel-none", json!({})), "none", "fingerabdruck");
        }
        if mean < MIN_COVERAGE {
            meaning.push(tx("mean-coverage", json!({})));
        }
        count("m-build", f["referenz"].clone());
        count("m-reads", passed["hauptzeilen"].clone());
        count("m-length", f["read_laenge"]["kennzahlen"]["median"].clone());
        if f["insertgroesse"]["kennzahlen"]["n"].as_u64().unwrap_or(0) > 0 {
            count("m-insert", f["insertgroesse"]["kennzahlen"]["median"].clone());
        }
        count("m-paired", json!(percent(&passed["anteil_richtiges_paar"], 2)));
        count("m-mismatch", json!(percent(&f["fehler"]["rate"], 3)));
        count("m-mapq0", json!(percent(&f["mapq"]["anteil_0"], 2)));
        count("m-fragment", json!(f["abdeckung"]["fragmente"]["mittel"].as_f64().map(|x| round(x, 2))));
        let rows: Vec<Value> = f["abdeckung"]["contigs"]
            .as_array()
            .into_iter()
            .flatten()
            .filter(|c| matches!(c["gruppe"].as_str(), Some("autosom" | "geschlecht" | "mito")))
            .map(|c| {
                let len = c["laenge"].as_f64().unwrap_or(0.0).max(1.0);
                json!([c["name"], round(c["mittel"].as_f64().unwrap_or(0.0), 2), round(100.0 * c["stellen_ab"][2].as_f64().unwrap_or(0.0) / len, 1), c["reads"]])
            })
            .collect();
        results.push(json!({"id": "chromosomes", "kind": "table", "title": tx("table-chrom", json!({})),
            "columns": [tx("col-chrom", json!({})), tx("col-mean", json!({})), tx("col-p20", json!({})), tx("col-reads", json!({}))], "rows": rows}));
    }
    if let Some(q) = percent(&f["qualitaet"]["anteil_q30"], 1) {
        add("read-quality", tx("read-quality", json!({"q30": q})), "certain", "qualitaet");
        check("q30", q, q >= 100.0 * MIN_Q30, tx("qc-least", json!({"x": 100.0 * MIN_Q30})));
    }
    if let Some(kb) = f["lesequalitaet"]["telomer"]["laenge_kb"].as_f64() {
        // the length is relative to all reads of a whole genome
        if passed.is_object() && f["abdeckung"]["geschlecht"]["deutung"] == "unbekannt" {
            add("telomere", tx("telomere-none", json!({})), "none", "lesequalitaet.telomer");
        } else {
            add("telomere", tx("telomere", json!({"kb": round(kb, 2)})), "partial", "lesequalitaet.telomer");
        }
    }
    if !passed.is_object() {
        let n: u64 = f["lesequalitaet"]["reads"].as_array().into_iter().flatten().filter_map(|m| m["reads"].as_u64()).sum();
        count("m-reads", json!(n));
    }
    results.insert(0, json!({"id": "counts", "kind": "table", "title": tx("table-counts", json!({})), "columns": [tx("col-measure", json!({})), tx("col-value", json!({}))], "rows": counts}));
    let all_ok = quality.iter().all(|q| q["ok"] != false);
    if all_ok && meaning.is_empty() && passed.is_object() {
        meaning.push(tx("mean-good", json!({})));
    }
    let mut limits = vec![];
    if passed.is_object() {
        limits.push(json!({"text": tx("limit-n", json!({})), "sample": false}));
        limits.push(json!({"text": tx("limit-ancestry", json!({})), "sample": false}));
    }
    limits.push(json!({"text": tx("limit-telomere", json!({})), "sample": false}));

    // the ancestry list names groups in the language of the reader: it travels as a message
    let (mut de, mut en) = (ftl(true), ftl(false));
    for x in &mut findings {
        if let Some(l) = x["text"].as_object_mut().and_then(|t| t.remove("lists")) {
            de += &format!("ancestry-list = {}\n", l[0].as_str().unwrap_or(""));
            en += &format!("ancestry-list = {}\n", l[1].as_str().unwrap_or(""));
        }
    }
    let version = &f["version"];
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert(
        "head".into(),
        json!({
            "title": tx("title", json!({})), "tool": "qc-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": o.commit,
            "counted_by": {"tool": f["werkzeug"], "version": version},
            "sample": o.sample, "inputs": o.inputs, "assembly": f["referenz"],
            "data": [{"name": "gnomAD v4.1 genomes, common SNVs", "version": crate::fingerprint::PANEL_ID}],
            "runtime_s": o.runtime.map(|t| round(t, 1)),
            "result": {"file": o.file, "schema": crate::facts::SCHEMA, "crc32": crc(o.bytes)},
            "notice": tx("ruo", json!({})),
        }),
    );
    part.insert("findings".into(), json!(findings));
    part.insert("results".into(), json!(results));
    part.insert("quality".into(), json!({"ok": all_ok, "items": quality}));
    part.insert("meaning".into(), json!(meaning));
    part.insert("method".into(), json!({"text": tx("method-text", json!({"sites": 12721})), "paper": {"text": tx("method-paper", json!({"link": REPO})), "doi": Value::Null, "url": REPO}}));
    part.insert("validation".into(), json!([]));
    part.insert("limits".into(), json!(limits));
    part.insert("references".into(), references());
    part.insert("messages".into(), json!({"de": de, "en": en}));
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap_or_default();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Value::Object(part)
}

fn references() -> Value {
    json!([
        {"id": "qc-wgs", "apa": format!("Jungwirth, P. (2026). qc-wgs: sample quality from whole-genome sequencing (Version {}) [Computer software].", env!("CARGO_PKG_VERSION")), "url": REPO},
        {"id": "mosdepth", "apa": "Pedersen, B. S., & Quinlan, A. R. (2018). Mosdepth: quick coverage calculation for genomes and exomes. Bioinformatics, 34(5), 867–868.", "doi": "10.1093/bioinformatics/btx699"},
        {"id": "verifybamid2", "apa": "Zhang, F., Flickinger, M., Gagliano Taliun, S. A., et al. (2020). Ancestry-agnostic estimation of DNA sample contamination from sequence reads. Genome Research, 30(2), 185–194.", "doi": "10.1101/gr.246934.118"},
        {"id": "somalier", "apa": "Pedersen, B. S., Bhetariya, P. J., Brown, J., et al. (2020). Somalier: rapid relatedness estimation for cancer and germline studies using efficient genome sketches. Genome Medicine, 12, 62.", "doi": "10.1186/s13073-020-00761-2"},
        {"id": "telseq", "apa": "Ding, Z., Mangino, M., Aviv, A., Spector, T., & Durbin, R. (2014). Estimating telomere length from whole genome sequence data. Nucleic Acids Research, 42(9), e75.", "doi": "10.1093/nar/gku181"},
        {"id": "gnomad", "apa": "Chen, S., Francioli, L. C., Goodrich, J. K., et al. (2024). A genomic mutational constraint map using variation in 76,156 human genomes. Nature, 625, 92–100.", "doi": "10.1038/s41586-023-06045-0"}
    ])
}

/// the part as plain text in one language
pub fn text(part: &Value, de: bool) -> String {
    let m = part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    let r = |t: &Value| if t.is_object() { resolve(&m, t, de) } else { t.as_str().map(|s| s.to_string()).unwrap_or_else(|| t.to_string()) };
    let sec = |k: &str| format!("\n{}\n", resolve(&m, &json!({"key": k}), de));
    let list = |v: &Value| v.as_array().cloned().unwrap_or_default();
    let h = &part["head"];
    let mut o = format!("{} · {} · qc-wgs {}\n{}\n", r(&h["title"]), r(&h["sample"]), r(&h["version"]), r(&h["notice"]));
    o += &sec("sec-findings");
    for f in list(&part["findings"]) {
        o += &format!("- {}\n", r(&f["text"]));
    }
    o += &sec("sec-results");
    for x in list(&part["results"]) {
        o += &format!("{}\n  {}\n", r(&x["title"]), list(&x["columns"]).iter().map(&r).collect::<Vec<_>>().join(" | "));
        for row in list(&x["rows"]) {
            o += &format!("  {}\n", list(&row).iter().map(&r).collect::<Vec<_>>().join(" | "));
        }
    }
    o += &sec("sec-quality");
    for q in list(&part["quality"]["items"]) {
        o += &format!("- [{}] {}: {} ({})\n", if q["ok"] == false { "!!" } else { "ok" }, r(&q["label"]), r(&q["value"]), r(&q["requirement"]));
    }
    o += &sec("sec-meaning");
    for t in list(&part["meaning"]) {
        o += &format!("- {}\n", r(&t));
    }
    o += &sec("sec-method");
    o += &format!("{}\n", r(&part["method"]["text"]));
    o += &sec("sec-limits");
    for t in list(&part["limits"]) {
        o += &format!("- {}\n", r(&t["text"]));
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_message_used_exists_and_has_the_same_arguments() {
        let src = include_str!("report.rs");
        for (i, _) in src.match_indices("tx(\"") {
            let key = src[i + 4..].split('"').next().unwrap();
            assert!(MSG.iter().any(|m| m.0 == key), "{key}");
        }
        let args = |s: &str| -> Vec<String> {
            let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
            v.sort();
            v
        };
        for (k, de, en) in MSG {
            assert_eq!(args(de), args(en), "{k}");
            assert!(MSG.iter().filter(|m| m.0 == *k).count() == 1, "{k} twice");
        }
    }
}
