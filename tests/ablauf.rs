//! The workflow figure docs/ablauf.html (English) and docs/ablauf.de.html (German). Its schema is
//! data: boxes, and arrows from box to box. Every arrow starts and ends at a box edge and crosses
//! no other box, no two arrows overlap, every text fits its box. Both pages draw the same data and
//! have the same sections, numbers, names and rows. Names and constants are those of the code, and
//! every measured number is the one in validation/results.
use serde_json::Value;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn read(name: &str) -> String {
    std::fs::read_to_string(format!("{ROOT}/{name}")).unwrap_or_else(|e| panic!("{name}: {e}"))
}

struct B {
    id: String,
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    kind: String,
}

fn page() -> String {
    read("docs/ablauf.html")
}

fn data() -> Value {
    let p = page();
    let a = p.find("<script type=\"application/json\" id=\"schema-data\">").unwrap();
    let a = a + p[a..].find('>').unwrap() + 1;
    let b = a + p[a..].find("</script>").unwrap();
    serde_json::from_str(&p[a..b]).unwrap()
}

/// the segment of an arrow, by the same rules as the drawing script
fn segment(a: &B, c: &B, route: &str) -> (f64, f64, f64, f64) {
    if route == "h" {
        let (lo, hi) = (a.y.max(c.y), (a.y + a.h).min(c.y + c.h));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px height", a.id, c.id);
        let y = (lo + hi) / 2.0;
        if c.x >= a.x + a.w { (a.x + a.w, y, c.x, y) } else {
            assert!(a.x >= c.x + c.w, "{} -> {}: boxes overlap horizontally", a.id, c.id);
            (a.x, y, c.x + c.w, y)
        }
    } else {
        let (lo, hi) = (a.x.max(c.x), (a.x + a.w).min(c.x + c.w));
        assert!(hi - lo >= 20.0, "{} -> {}: boxes share less than 20 px width", a.id, c.id);
        let x = (lo + hi) / 2.0;
        if c.y >= a.y + a.h { (x, a.y + a.h, x, c.y) } else {
            assert!(a.y >= c.y + c.h, "{} -> {}: boxes overlap vertically", a.id, c.id);
            (x, a.y, x, c.y + c.h)
        }
    }
}

/// an axis-parallel segment passes through the inside of a box (touching an edge is not)
fn crosses(s: (f64, f64, f64, f64), b: &B) -> bool {
    let (x1, x2) = (s.0.min(s.2), s.0.max(s.2));
    let (y1, y2) = (s.1.min(s.3), s.1.max(s.3));
    x2 > b.x && x1 < b.x + b.w && y2 > b.y && y1 < b.y + b.h
}

#[test]
fn schema_is_consistent() {
    let d = data();
    let boxes: Vec<B> = d["boxes"].as_array().unwrap().iter().map(|b| B {
        id: b["id"].as_str().unwrap().into(),
        x: b["x"].as_f64().unwrap(),
        y: b["y"].as_f64().unwrap(),
        w: b["w"].as_f64().unwrap(),
        h: b["h"].as_f64().unwrap(),
        kind: b["kind"].as_str().unwrap().into(),
    }).collect();
    let get = |id: &str| boxes.iter().find(|b| b.id == id).unwrap_or_else(|| panic!("no box {id}"));
    // boxes inside the picture, apart from each other, their text inside
    for (i, b) in boxes.iter().enumerate() {
        assert!(b.x >= 0.0 && b.y >= 0.0 && b.x + b.w <= 1260.0 && b.y + b.h <= 680.0, "{} outside", b.id);
        for c in &boxes[i + 1..] {
            let apart = b.x + b.w <= c.x || c.x + c.w <= b.x || b.y + b.h <= c.y || c.y + c.h <= b.y;
            assert!(apart, "{} and {} overlap", b.id, c.id);
        }
        let raw = &d["boxes"][i];
        assert_eq!(raw["lines"].as_array().unwrap().len(), raw["lines_en"].as_array().unwrap().len(), "{}: lines_en", b.id);
        for (tk, lk) in [("title", "lines"), ("title_en", "lines_en")] {
            // IBM Plex Mono: 0.6 em per character; title and lines 15 units (6 pt in the printed report,
            // where 1260 units are 510 pt wide), 8 units padding
            let title = raw[tk].as_str().unwrap().chars().count() as f64 * 15.0 * 0.6;
            assert!(title <= b.w - 16.0, "{}: {tk} too wide", b.id);
            let lines = raw[lk].as_array().unwrap();
            for l in lines {
                assert!(l.as_str().unwrap().chars().count() as f64 * 15.0 * 0.6 <= b.w - 16.0, "{}: line too wide: {l}", b.id);
            }
            let last = if lines.is_empty() { 26.0 } else { 40.0 + (lines.len() - 1) as f64 * 19.0 + 5.0 };
            assert!(last <= b.h, "{}: text too tall", b.id);
        }
    }
    // lane labels and lines lie between boxes
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        assert!(l["label_en"].as_str().is_some(), "lane {y} without label_en");
        for b in &boxes {
            assert!(!(y - 14.0 < b.y + b.h && y + 8.0 > b.y), "lane label at {y} touches box {}", b.id);
        }
    }
    let mut segs = vec![];
    for a in d["arrows"].as_array().unwrap() {
        let (f, t) = (get(a["from"].as_str().unwrap()), get(a["to"].as_str().unwrap()));
        let s = segment(f, t, a["route"].as_str().unwrap());
        for b in &boxes {
            if b.id != f.id && b.id != t.id {
                assert!(!crosses(s, b), "arrow {} -> {} crosses box {}", f.id, t.id, b.id);
            }
        }
        for (o, (of, ot)) in &segs {
            let o: &(f64, f64, f64, f64) = o;
            let same_line = (s.0 == s.2 && o.0 == o.2 && s.0 == o.0) || (s.1 == s.3 && o.1 == o.3 && s.1 == o.1);
            if same_line {
                let (a1, a2) = if s.0 == s.2 { (s.1.min(s.3), s.1.max(s.3)) } else { (s.0.min(s.2), s.0.max(s.2)) };
                let (b1, b2) = if o.0 == o.2 { (o.1.min(o.3), o.1.max(o.3)) } else { (o.0.min(o.2), o.0.max(o.2)) };
                assert!(a2 <= b1 || b2 <= a1, "arrows {} -> {} and {of} -> {ot} overlap", f.id, t.id);
            }
        }
        segs.push((s, (f.id.clone(), t.id.clone())));
    }
    // every box but the inputs has an arrow in; every input has an arrow out
    for b in &boxes {
        let into = segs.iter().any(|(_, (_, t))| *t == b.id);
        let out = segs.iter().any(|(_, (f, _))| *f == b.id);
        if b.kind == "in" {
            assert!(out && !into, "input {} must only have arrows out", b.id);
        } else {
            assert!(into, "box {} has no arrow in", b.id);
        }
        if b.kind == "out" {
            assert!(!out, "output {} has an arrow out", b.id);
        }
    }
}

/// names and constants on the page that the code must have
#[test]
fn names_match_code() {
    let p = page();
    let main = read("src/main.rs");
    for step in ["count", "evaluate", "write"] {
        assert!(main.contains(&format!("begin(\"{step}\"")), "step {step} not in src/main.rs");
        assert!(p.contains(&format!("<tr><td><code>{step}</code>")), "step {step} missing on the page");
    }
    for option in ["--mosdepth", "--by", "--thresholds", "--per-base"] {
        assert!(main.contains(option) && p.contains(&format!("<code>{option}</code>")), "{option}");
    }
    let sites = |f: &str| read(f).lines().filter(|l| !l.starts_with('#') && !l.is_empty()).count();
    assert_eq!((sites("data/sites_gnomad41.tsv"), qc_wgs::fingerprint::PANEL_ID), (12_721, "gnomad41-12721"));
    assert!(p.contains("12,721 sites on GRCh38") && p.contains("12,692 of them on GRCh37"));
    assert_eq!((qc_wgs::fingerprint::MIN_BASEQ, qc_wgs::fingerprint::MIN_MAPQ), (20, 20));
    assert!(p.contains("bases with quality 20 or more in reads with mapping quality 20 or more"));
    assert_eq!((qc_wgs::readqc::ADAPTERS.len(), qc_wgs::readqc::TEL_K), (7, 7));
    assert!(p.contains("7 adapter starts") && p.contains("at least 7 repeats"));
}

/// `data-v="file:key|key:column"`: the row whose first columns are the keys; a column with % is
/// shown in percent points
#[test]
fn numbers_from_validation() {
    let all = numbers(&page());
    assert!(all.len() >= 10, "only {} numbers with a source", all.len());
    for (src, shown) in all {
        let c: Vec<&str> = src.split(':').collect();
        let t = read(&format!("validation/results/{}", c[0]));
        let mut rows = t.lines().map(|l| l.split('\t').collect::<Vec<_>>());
        let head = rows.next().unwrap();
        let keys: Vec<&str> = c[1].split('|').collect();
        let row = rows.find(|r| r.starts_with(&keys)).unwrap_or_else(|| panic!("{src}: no such row"));
        let at = head.iter().position(|h| *h == c[2].trim_end_matches('%')).unwrap_or_else(|| panic!("{src}: no such column"));
        let want = if c[2].ends_with('%') { format!("{:.2}", 100.0 * row[at].parse::<f64>().unwrap().abs()) } else { row[at].to_string() };
        assert_eq!(shown.replace(',', ""), want, "{src}");
    }
}

/// the text between `start` and the next `end`
fn block<'a>(p: &'a str, start: &str, end: &str) -> &'a str {
    let a = p.find(start).unwrap_or_else(|| panic!("{start} not found"));
    let b = a + p[a..].find(end).unwrap();
    &p[a..b]
}

/// all values of an attribute, in page order
fn attrs(p: &str, key: &str) -> Vec<String> {
    let k = format!(" {key}=\"");
    p.match_indices(&k).map(|(i, _)| {
        let r = &p[i + k.len()..];
        r[..r.find('"').unwrap()].to_string()
    }).collect()
}

/// every `data-v` source with the number shown
fn numbers(p: &str) -> Vec<(String, String)> {
    p.match_indices("data-v=\"").map(|(i, _)| {
        let r = &p[i + 8..];
        (r[..r.find('"').unwrap()].to_string(), r[r.find('>').unwrap() + 1..r.find('<').unwrap()].to_string())
    }).collect()
}

fn codes(p: &str) -> std::collections::BTreeSet<String> {
    p.match_indices("<code>").map(|(i, _)| {
        let r = &p[i + 6..];
        r[..r.find("</code>").unwrap()].to_string()
    }).collect()
}

#[test]
fn german_page_matches_english_page() {
    let (en, de) = (read("docs/ablauf.html"), read("docs/ablauf.de.html"));
    assert!(de.contains("<html lang=\"de\">") && en.contains("<html lang=\"en\">"));
    assert!(de.contains("href=\"ablauf.html\"") && en.contains("href=\"ablauf.de.html\""), "the pages must link to each other");
    let s = ("<script type=\"application/json\" id=\"schema-data\">", "</script>");
    assert_eq!(block(&de, s.0, s.1), block(&en, s.0, s.1), "schema data differs between the pages");
    // the drawing script is the same; it takes the _en labels when the page is English
    let js = ("const en=document.documentElement.lang==='en'", "</script>");
    assert_eq!(block(&de, js.0, js.1), block(&en, js.0, js.1), "drawing script differs between the pages");
    assert_eq!(attrs(&de, "id"), attrs(&en, "id"), "sections differ");
    let english: Vec<(String, String)> = numbers(&de)
        .into_iter()
        .map(|(src, n)| (src, n.chars().map(|c| match c { '.' => ',', ',' => '.', c => c }).collect()))
        .collect();
    assert_eq!(english, numbers(&en), "numbers with a source differ");
    assert_eq!(codes(&de), codes(&en), "names in <code> differ");
    assert_eq!(de.matches("<tr>").count(), en.matches("<tr>").count(), "table rows differ");
}

#[test]
fn english_page_has_no_german_text() {
    let en = read("docs/ablauf.html");
    let a = en.find("id=\"schema-data\"").unwrap();
    let b = a + en[a..].find("</script>").unwrap();
    let text = format!("{}{}", &en[..a], &en[b..]).to_lowercase();
    for w in [" und ", " der ", " die ", " das ", " nicht ", " wird ", " eine ", " mit ", " für ", " über ", " oder ", " ist "] {
        assert!(!text.contains(w), "German word '{}' on the English page", w.trim());
    }
}
