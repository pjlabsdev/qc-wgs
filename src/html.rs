//! `PREFIX.html`: the result page, built only from the facts (`PREFIX.json`) and the report part
//! (`PREFIX.report.json`). One self-contained file in English and German, light and dark, with the
//! tabs result and details. Language and tabs work without JavaScript, and all figures are plain
//! SVG, so the page also shows in previews that run no scripts.
use crate::report::{REPO, resolve};
use serde_json::{Value, json};
use std::fmt::Write;

const CSS: &str = include_str!("html/page.css");
const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");
const JS: &str = "const L=document.getElementById('L-de'),E=document.getElementById('L-en');try{const s=localStorage.getItem('qc-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('qc-wgs-lang',l)}catch(e){}}[L,E].forEach(x=>x.addEventListener('change',lang));lang();document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));";

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or(0.0)
}

fn list(v: &Value) -> &[Value] {
    v.as_array().map_or(&[], |a| a)
}

/// `[[value, count], ...]` as a dense vector up to `cut`
fn dense(v: &Value, cut: usize) -> Vec<f64> {
    let mut o = vec![0.0; cut + 1];
    for p in list(v) {
        if let Some(x) = p[0].as_u64().and_then(|i| o.get_mut(i as usize)) {
            *x = f(&p[1]);
        }
    }
    o
}

/// One language of the page.
struct Lang {
    de: bool,
    messages: String,
}

impl Lang {
    fn t<'a>(&self, de: &'a str, en: &'a str) -> &'a str {
        if self.de { de } else { en }
    }
    /// number with `d` digits, in the notation of the language
    fn num(&self, x: f64, d: usize) -> String {
        let s = format!("{:.d$}", x.abs());
        let (whole, part) = s.split_once('.').map_or((s.as_str(), None), |(a, b)| (a, Some(b)));
        let (group, point) = if self.de { ('.', ',') } else { (',', '.') };
        let mut o = String::new();
        if x < 0.0 && s.bytes().any(|b| (b'1'..=b'9').contains(&b)) {
            o.push('-');
        }
        for (i, c) in whole.chars().enumerate() {
            if i > 0 && (whole.len() - i).is_multiple_of(3) {
                o.push(group);
            }
            o.push(c);
        }
        if let Some(p) = part {
            o.push(point);
            o += p;
        }
        o
    }
    fn int(&self, v: &Value) -> String {
        v.as_f64().map_or("-".into(), |x| self.num(x, 0))
    }
    /// share (0 to 1) as percent
    fn pct(&self, v: &Value, d: usize) -> String {
        v.as_f64().map_or("-".into(), |x| format!("{} %", self.num(100.0 * x, d)))
    }
    /// short number for an axis
    fn tick(&self, x: f64, step: f64) -> String {
        self.num(x, if step >= 1.0 { 0 } else { (-step.log10()).ceil() as usize })
    }
    fn msg(&self, t: &Value) -> String {
        esc(&resolve(&self.messages, t, self.de))
    }
}

/// step of a round axis: 1, 2 or 5 times a power of ten, about `n` steps up to `top`
fn step(top: f64, n: f64) -> f64 {
    let raw = (top / n).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw * 0.999_999).unwrap_or(p * 10.0)
}

const W: f64 = 920.0;
const LEFT: f64 = 78.0;
const RIGHT: f64 = 16.0;
const TOP: f64 = 14.0;

/// A chart with a round axis on each side and a title with unit on both.
struct Chart<'a> {
    l: &'a Lang,
    h: f64,
    x: (f64, f64),
    y: (f64, f64),
    body: String,
}

impl<'a> Chart<'a> {
    fn new(l: &'a Lang, h: f64, x: (f64, f64), y: (f64, f64), x_title: &str, y_title: &str) -> Self {
        // the y axis ends on a tick
        let sy = step(y.1 - y.0, 4.0);
        let y = (y.0, (y.1 / sy).ceil().max(y.0 / sy + 1.0) * sy);
        let mut c = Chart { l, h, x, y, body: String::new() };
        let (bottom, right) = (h - 44.0, W - RIGHT);
        let mut v = (y.0 / sy).ceil() * sy;
        while v <= y.1 + sy * 1e-6 {
            let py = c.py(v);
            let _ = write!(c.body, "<line class=\"grid\" x1=\"{LEFT}\" x2=\"{right}\" y1=\"{py:.1}\" y2=\"{py:.1}\"/><line class=\"axl\" x1=\"{}\" x2=\"{LEFT}\" y1=\"{py:.1}\" y2=\"{py:.1}\"/><text class=\"ax\" x=\"{}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", LEFT - 5.0, LEFT - 9.0, py + 4.0, l.tick(v, sy));
            v += sy;
        }
        let sx = step(x.1 - x.0, 9.0);
        let mut v = (x.0 / sx).ceil() * sx;
        while v <= x.1 + sx * 1e-6 {
            let px = c.px(v);
            let _ = write!(c.body, "<line class=\"axl\" x1=\"{px:.1}\" x2=\"{px:.1}\" y1=\"{bottom}\" y2=\"{}\"/><text class=\"ax\" x=\"{px:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", bottom + 5.0, bottom + 18.0, l.tick(v, sx));
            v += sx;
        }
        c.axes(x_title, y_title);
        c
    }
    fn axes(&mut self, x_title: &str, y_title: &str) {
        let (bottom, mid) = (self.h - 44.0, (TOP + self.h - 44.0) / 2.0);
        let _ = write!(
            self.body,
            "<line class=\"axl\" x1=\"{LEFT}\" x2=\"{LEFT}\" y1=\"{TOP}\" y2=\"{bottom}\"/><line class=\"axl\" x1=\"{LEFT}\" x2=\"{}\" y1=\"{bottom}\" y2=\"{bottom}\"/><text class=\"axt\" x=\"{}\" y=\"{}\" text-anchor=\"middle\">{}</text><text class=\"axt\" transform=\"translate(14 {mid}) rotate(-90)\" text-anchor=\"middle\">{}</text>",
            W - RIGHT,
            (LEFT + W - RIGHT) / 2.0,
            self.h - 6.0,
            esc(x_title),
            esc(y_title)
        );
    }
    fn px(&self, v: f64) -> f64 {
        LEFT + (v - self.x.0) / (self.x.1 - self.x.0) * (W - RIGHT - LEFT)
    }
    fn py(&self, v: f64) -> f64 {
        let bottom = self.h - 44.0;
        bottom - (v.clamp(self.y.0, self.y.1) - self.y.0) / (self.y.1 - self.y.0) * (bottom - TOP)
    }
    fn path(&self, p: &[(f64, f64)]) -> String {
        p.iter().enumerate().map(|(i, (x, y))| format!("{}{:.1} {:.1}", if i == 0 { "M" } else { "L" }, self.px(*x), self.py(*y))).collect()
    }
    fn line(&mut self, class: &str, p: &[(f64, f64)]) {
        let d = self.path(p);
        let _ = write!(self.body, "<path class=\"{class}\" d=\"{d}\"/>");
    }
    /// area between two curves
    fn band(&mut self, class: &str, top: &[(f64, f64)], base: &[(f64, f64)]) {
        let back: Vec<(f64, f64)> = base.iter().rev().copied().collect();
        let d = format!("{}{}Z", self.path(top), self.path(&back).replacen('M', "L", 1));
        let _ = write!(self.body, "<path class=\"{class}\" d=\"{d}\"/>");
    }
    fn area(&mut self, p: &[(f64, f64)]) {
        let base: Vec<(f64, f64)> = p.iter().map(|(x, _)| (*x, 0.0)).collect();
        self.band("a1", p, &base);
        self.line("s1", p);
    }
    /// dashed vertical line with its name; the name moves to the left side near the right edge
    fn mark(&mut self, at: f64, name: &str, row: f64) {
        let x = self.px(at);
        let left = x > W * 0.7;
        let _ = write!(self.body, "<line class=\"lim\" x1=\"{x:.1}\" x2=\"{x:.1}\" y1=\"{TOP}\" y2=\"{}\"/><text class=\"val\" x=\"{:.1}\" y=\"{}\" text-anchor=\"{}\">{}</text>", self.h - 44.0, if left { x - 6.0 } else { x + 6.0 }, TOP + 11.0 + 15.0 * row, if left { "end" } else { "start" }, esc(name));
    }
    fn svg(self, label: &str) -> String {
        let _ = self.l;
        format!("<svg viewBox=\"0 0 {W} {}\" role=\"img\" aria-label=\"{}\">{}</svg>", self.h, esc(label), self.body)
    }
}

/// Vertical bars with a name below each.
fn bars(l: &Lang, h: f64, items: &[(String, f64)], digits: usize, x_title: &str, y_title: &str, limit: Option<f64>) -> String {
    let top = items.iter().map(|i| i.1).chain(limit).fold(0.0, f64::max).max(1e-9);
    let mut c = Chart { l, h, x: (0.0, items.len() as f64), y: (0.0, top), body: String::new() };
    let s = step(top, 4.0);
    c.y.1 = (top * 1.06 / s).ceil() * s;
    let mut v = 0.0;
    while v <= c.y.1 + s * 1e-6 {
        let py = c.py(v);
        let _ = write!(c.body, "<line class=\"grid\" x1=\"{LEFT}\" x2=\"{}\" y1=\"{py:.1}\" y2=\"{py:.1}\"/><line class=\"axl\" x1=\"{}\" x2=\"{LEFT}\" y1=\"{py:.1}\" y2=\"{py:.1}\"/><text class=\"ax\" x=\"{}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", W - RIGHT, LEFT - 5.0, LEFT - 9.0, py + 4.0, l.tick(v, s));
        v += s;
    }
    let bottom = h - 44.0;
    let slot = (W - RIGHT - LEFT) / items.len().max(1) as f64;
    let wide = (slot * 0.66).min(56.0);
    for (i, (name, v)) in items.iter().enumerate() {
        let (mid, y) = (LEFT + slot * (i as f64 + 0.5), c.py(*v));
        let _ = write!(c.body, "<rect class=\"b1\" x=\"{:.1}\" y=\"{y:.1}\" width=\"{wide:.1}\" height=\"{:.1}\"/><text class=\"val\" x=\"{mid:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text><text class=\"ax\" x=\"{mid:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", mid - wide / 2.0, bottom - y, y - 5.0, l.num(*v, digits), bottom + 18.0, esc(name));
    }
    if let Some(v) = limit {
        let py = c.py(v);
        let _ = write!(c.body, "<line class=\"lim\" x1=\"{LEFT}\" x2=\"{}\" y1=\"{py:.1}\" y2=\"{py:.1}\"/>", W - RIGHT);
    }
    c.axes(x_title, y_title);
    c.svg(y_title)
}

fn main_contigs(facts: &Value) -> Vec<&Value> {
    list(&facts["abdeckung"]["contigs"]).iter().filter(|c| matches!(c["gruppe"].as_str(), Some("autosom" | "geschlecht"))).collect()
}

fn short(c: &Value) -> String {
    let n = c["name"].as_str().unwrap_or("");
    n.strip_prefix("chr").unwrap_or(n).to_string()
}

/// All chromosomes, one cell per million bases, coloured by the coverage relative to the autosomes.
fn karyogram(l: &Lang, facts: &Value) -> String {
    let chroms = main_contigs(facts);
    let mean = f(&facts["abdeckung"]["autosomen"]["mittel"]);
    let bin = f(&facts["abdeckung"]["fach_basen"]).max(1.0);
    let longest = chroms.iter().map(|c| f(&c["laenge"])).fold(1.0, f64::max);
    if chroms.is_empty() || mean <= 0.0 {
        return String::new();
    }
    let (left, right, row) = (44.0, 78.0, 19.0);
    let scale = (W - left - right) / longest;
    let per = (1e6 / bin).round().max(1.0) as usize;
    let bottom = chroms.len() as f64 * row + 6.0;
    let mut o = format!("<svg viewBox=\"0 0 {W} {}\" role=\"img\" aria-label=\"{}\">", bottom + 42.0, l.t("Abdeckung entlang der Chromosomen", "Coverage along the chromosomes"));
    for (i, c) in chroms.iter().enumerate() {
        let y = i as f64 * row + 4.0;
        let len = f(&c["laenge"]);
        let mut paths: [String; 6] = Default::default();
        for (k, cell) in list(&c["faecher"]).chunks(per).enumerate() {
            let from = (k * per) as f64 * bin;
            let width = (len - from).min(1e6);
            let r = cell.iter().map(f).sum::<f64>() / width.max(1.0) / mean;
            let class = if r < 0.02 { 0 } else { 1 + [0.25, 0.75, 1.25, 1.75].iter().filter(|b| r >= **b).count() };
            let _ = write!(paths[class], "M{:.1} {y}h{:.2}v13h-{:.2}z", left + from * scale, width * scale + 0.15, width * scale + 0.15);
        }
        let _ = write!(o, "<text class=\"ax\" x=\"{}\" y=\"{}\" text-anchor=\"end\">{}</text>", left - 8.0, y + 11.0, esc(&short(c)));
        for (k, p) in paths.iter().enumerate().filter(|p| !p.1.is_empty()) {
            let _ = write!(o, "<path class=\"c{k}\" d=\"{p}\"/>");
        }
        let _ = write!(o, "<text class=\"val\" x=\"{:.1}\" y=\"{}\">{}x</text>", left + len * scale + 8.0, y + 11.0, l.num(f(&c["mittel"]), 1));
    }
    let _ = write!(o, "<line class=\"axl\" x1=\"{left}\" x2=\"{:.1}\" y1=\"{bottom}\" y2=\"{bottom}\"/>", left + longest * scale);
    for m in (0..=(longest / 5e7) as usize).map(|i| i as f64 * 50.0) {
        let x = left + m * 1e6 * scale;
        let _ = write!(o, "<line class=\"axl\" x1=\"{x:.1}\" x2=\"{x:.1}\" y1=\"{bottom}\" y2=\"{}\"/><text class=\"ax\" x=\"{x:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>", bottom + 5.0, bottom + 18.0, l.num(m, 0));
    }
    let _ = write!(o, "<text class=\"axt\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text></svg><div class=\"keys\">", left + longest * scale / 2.0, bottom + 36.0, l.t("Ort auf dem Chromosom (Mio. Basen)", "Position on the chromosome (million bases)"));
    for (k, de, en) in [(0, "keine Reads", "no reads"), (1, "unter 0,25", "below 0.25"), (2, "0,25 bis 0,75 (eine Kopie)", "0.25 to 0.75 (one copy)"), (3, "0,75 bis 1,25 (zwei Kopien)", "0.75 to 1.25 (two copies)"), (4, "1,25 bis 1,75 (drei Kopien)", "1.25 to 1.75 (three copies)"), (5, "ab 1,75", "from 1.75")] {
        let _ = write!(o, "<span><svg width=\"12\" height=\"12\" viewBox=\"0 0 12 12\"><rect class=\"c{k}\" width=\"12\" height=\"12\"/></svg>{}</span>", l.t(de, en));
    }
    o + "</div>"
}

fn key(class: &str, area: Option<&str>, text: &str) -> String {
    let a = area.map(|a| format!("<rect class=\"{a}\" width=\"26\" height=\"12\"/>")).unwrap_or_default();
    format!("<span><svg width=\"26\" height=\"12\" viewBox=\"0 0 26 12\">{a}<line class=\"{class}\" x1=\"0\" x2=\"26\" y1=\"6\" y2=\"6\"/></svg>{}</span>", esc(text))
}

fn fig(title: &str, svg: String, note: &str) -> String {
    if svg.is_empty() {
        return String::new();
    }
    format!("<h2>{title}</h2><div class=\"panel fig\">{svg}<p class=\"note\">{note}</p></div>")
}

fn table(head: &[&str], numbers_from: usize, rows: &[Vec<String>]) -> String {
    let class = |i: usize| if i >= numbers_from { " class=\"n\"" } else { "" };
    let h: String = head.iter().enumerate().map(|(i, c)| format!("<th{}>{c}</th>", class(i))).collect();
    let b: String = rows.iter().map(|r| format!("<tr>{}</tr>", r.iter().enumerate().map(|(i, c)| format!("<td{}>{c}</td>", class(i))).collect::<String>())).collect();
    format!("<div class=\"panel\"><table>{}<tbody>{b}</tbody></table></div>", if head.is_empty() { String::new() } else { format!("<thead><tr>{h}</tr></thead>") })
}

/// per cycle: value of a field, for one mate
fn cycles(m: &Value, field: &str, times: f64) -> Vec<(f64, f64)> {
    list(&m["je_zyklus"]).iter().enumerate().filter_map(|(i, z)| Some((i as f64 + 1.0, z[field].as_f64()? * times))).collect()
}

fn coverage_chart(l: &Lang, facts: &Value) -> String {
    let a = &facts["abdeckung"]["autosomen"];
    let (mean, length) = (f(&a["mittel"]), f(&a["laenge"]));
    if mean < 1.0 {
        return String::new();
    }
    let cut = ((mean * 2.5).ceil() as usize).clamp(10, 999);
    let p: Vec<(f64, f64)> = dense(&a["verteilung"], cut).iter().enumerate().skip(1).map(|(d, n)| (d as f64, 100.0 * n / length)).collect();
    let top = p.iter().map(|x| x.1).fold(0.0, f64::max);
    let mut c = Chart::new(l, 270.0, (0.0, cut as f64), (0.0, top), l.t("Abdeckung (Reads je Stelle)", "Coverage (reads per position)"), l.t("Stellen der Autosomen (%)", "Positions of autosomes (%)"));
    c.area(&p);
    c.mark(crate::report::MIN_COVERAGE, l.t("Grenze 20x", "limit 20x"), 0.0);
    c.mark(mean, &format!("{} {}x", l.t("Mittel", "mean"), l.num(mean, 1)), 1.0);
    c.svg(l.t("Verteilung der Abdeckung", "Distribution of the coverage"))
}

fn quality_chart(l: &Lang, facts: &Value) -> String {
    let mates = list(&facts["lesequalitaet"]["reads"]);
    let last = mates.iter().map(|m| list(&m["je_zyklus"]).len()).max().unwrap_or(0);
    if last < 2 {
        return String::new();
    }
    let top = mates.iter().flat_map(|m| cycles(m, "q_p90", 1.0)).map(|p| p.1).fold(40.0, f64::max);
    let mut c = Chart::new(l, 270.0, (1.0, last as f64), (0.0, top), l.t("Zyklus (Base im Read)", "Cycle (base in the read)"), l.t("Basenqualität (Phred)", "Base quality (Phred)"));
    let mut keys = String::new();
    for (i, m) in mates.iter().enumerate().take(2) {
        let (line, area) = [("s1", "a1"), ("s2", "a2")][i];
        c.band(area, &cycles(m, "q_p90", 1.0), &cycles(m, "q_p10", 1.0));
        c.line(line, &cycles(m, "q_mittel", 1.0));
        keys += &key(line, Some(area), &format!("Read {} ({}, {} Reads)", i + 1, l.t("Mittel; Fläche 10 bis 90 %", "mean; area 10 to 90 %"), l.int(&m["reads"])));
    }
    format!("{}<div class=\"keys\">{keys}</div>", c.svg(l.t("Basenqualität je Zyklus", "Base quality per cycle")))
}

fn insert_chart(l: &Lang, facts: &Value) -> String {
    let i = &facts["insertgroesse"];
    let n = f(&i["kennzahlen"]["n"]);
    if n < 100.0 {
        return String::new();
    }
    let cut = ((f(&i["kennzahlen"]["p95"]) * 1.5 / 100.0).ceil() as usize * 100).clamp(200, 2000);
    let p: Vec<(f64, f64)> = dense(&i["verteilung"], cut).iter().enumerate().map(|(x, y)| (x as f64, 100.0 * y / n)).collect();
    let top = p.iter().take(cut).map(|x| x.1).fold(0.0, f64::max);
    let mut c = Chart::new(l, 250.0, (0.0, cut as f64), (0.0, top), l.t("Insertgröße (Basen)", "Insert size (bases)"), l.t("Paare (%)", "Pairs (%)"));
    c.area(&p[..cut]);
    let m = f(&i["kennzahlen"]["median"]);
    c.mark(m, &format!("Median {}", l.num(m, 0)), 0.0);
    c.svg(l.t("Verteilung der Insertgröße", "Distribution of the insert size"))
}

fn gc_chart(l: &Lang, facts: &Value) -> String {
    let mates = list(&facts["lesequalitaet"]["reads"]);
    let series: Vec<Vec<(f64, f64)>> = mates
        .iter()
        .take(2)
        .map(|m| {
            let v: Vec<f64> = list(&m["gc_prozent"]).iter().map(f).collect();
            let sum: f64 = v.iter().sum::<f64>().max(1.0);
            v.iter().enumerate().map(|(i, x)| (i as f64, 100.0 * x / sum)).collect()
        })
        .collect();
    let top = series.iter().flatten().map(|p| p.1).fold(0.0, f64::max);
    if top <= 0.0 {
        return String::new();
    }
    let mut c = Chart::new(l, 240.0, (0.0, 100.0), (0.0, top), l.t("GC-Anteil des Reads (%)", "GC content of the read (%)"), "Reads (%)");
    let mut keys = String::new();
    for (i, s) in series.iter().enumerate() {
        c.line(["s1", "s2"][i], s);
        keys += &key(["s1", "s2"][i], None, &format!("Read {}", i + 1));
    }
    format!("{}<div class=\"keys\">{keys}</div>", c.svg(l.t("GC-Anteil je Read", "GC content per read")))
}

fn base_chart(l: &Lang, m: &Value, name: &str) -> String {
    let last = list(&m["je_zyklus"]).len();
    if last < 2 {
        return String::new();
    }
    let sets = [("s1", "A", cycles(m, "a", 100.0)), ("s2", "C", cycles(m, "c", 100.0)), ("s3", "G", cycles(m, "g", 100.0)), ("s4", "T", cycles(m, "t", 100.0))];
    let top = sets.iter().flat_map(|s| &s.2).map(|p| p.1).fold(0.0, f64::max);
    let mut c = Chart::new(l, 220.0, (1.0, last as f64), (0.0, top), l.t("Zyklus (Base im Read)", "Cycle (base in the read)"), l.t("Anteil der Basen (%)", "Share of bases (%)"));
    let mut keys = String::new();
    for (class, base, p) in &sets {
        c.line(class, p);
        keys += &key(class, None, base);
    }
    format!("<h3>{name}</h3>{}<div class=\"keys\">{keys}</div>", c.svg(name))
}

/// Rated items: key in the facts, German, English, kind of the value (share, number, quality).
const RATINGS: [(&str, &str, &str, char); 11] = [
    ("qualitaet_unteres_viertel", "Unteres Viertel der Qualität, schlechtester Zyklus", "Lower quartile of quality, worst cycle", 'q'),
    ("qualitaet_median", "Median der Qualität, schlechtester Zyklus", "Median quality, worst cycle", 'q'),
    ("qualitaet_haeufigstes_mittel", "Häufigste mittlere Qualität eines Reads", "Most common mean quality of a read", 'q'),
    ("qualitaet_je_kachel", "Schlechteste Kachel gegen alle Kacheln", "Worst tile against all tiles", 'q'),
    ("basen_je_zyklus", "Größter Unterschied A zu T oder G zu C", "Largest difference of A to T or G to C", '%'),
    ("gc_verteilung", "GC-Anteil, Abweichung von der Normalverteilung", "GC content, deviation from a normal distribution", '%'),
    ("n_je_zyklus", "Unbestimmte Basen (N), schlechtester Zyklus", "Unknown bases (N), worst cycle", '%'),
    ("read_laengen", "Verschiedene Read-Längen", "Different read lengths", 'n'),
    ("wiederholte_reads", "Wiederholte Reads", "Repeated reads", '%'),
    ("haeufige_sequenzen", "Häufigste Sequenz", "Most frequent sequence", '%'),
    ("adapter", "Häufigster Adapter", "Most frequent adapter", '%'),
];

/// Share of the reads by how often they occur, one row of bars per mate.
fn repeats_chart(l: &Lang, mates: &[Value]) -> String {
    let mut out = String::new();
    for (i, m) in mates.iter().enumerate().take(2) {
        let levels = list(&m["wiederholungen"]["stufen"]);
        if levels.is_empty() {
            continue;
        }
        let name = |k: usize| {
            let from = f(&levels[k][0]);
            match levels.get(k + 1).map(|n| f(&n[0])) {
                Some(next) if next == from + 1.0 => l.num(from, 0),
                _ => format!("≥{}", l.num(from, 0)),
            }
        };
        let items: Vec<(String, f64)> = (0..levels.len()).map(|k| (name(k), 100.0 * f(&levels[k][1]))).collect();
        let title = format!("Read {}: {} {}", i + 1, l.pct(&m["wiederholungen"]["verbleibend_anteil"], 1), l.t("bleiben, wenn jede Sequenz einmal zählt", "remain if every sequence counts once"));
        out += &format!("<h3>{title}</h3>{}", bars(l, 230.0, &items, 1, l.t("Vorkommen derselben Sequenz", "Occurrences of the same sequence"), "Reads (%)", None));
    }
    out
}

fn mapq_chart(l: &Lang, facts: &Value) -> String {
    let n = f(&facts["mapq"]["reads"]);
    if n <= 0.0 {
        return String::new();
    }
    let d = dense(&facts["mapq"]["verteilung"], 254);
    let sum = |a: usize, b: usize| 100.0 * d[a..=b].iter().sum::<f64>() / n;
    let items: Vec<(String, f64)> = [(0, 0), (1, 9), (10, 19), (20, 29), (30, 39), (40, 49), (50, 59), (60, 254)]
        .iter()
        .map(|&(a, b)| (if a == b { "0".into() } else if a == 60 { l.t("ab 60", "from 60").into() } else { format!("{a}-{b}") }, sum(a, b)))
        .collect();
    bars(l, 230.0, &items, 1, "MAPQ", "Reads (%)", None)
}

fn file_name(facts: &Value) -> String {
    let d = &facts["datei"];
    let one = |p: &Value| p.as_str().unwrap_or("").rsplit(['/', '\\']).next().unwrap_or("").to_string();
    if d["fastq"].is_array() { list(&d["fastq"]).iter().map(one).collect::<Vec<_>>().join(", ") } else { one(&d["bam"]) }
}

fn finding<'a>(part: &'a Value, id: &str) -> Option<&'a Value> {
    list(&part["findings"]).iter().find(|x| x["id"] == id)
}

fn result_tab(l: &Lang, facts: &Value, part: &Value) -> String {
    let mut o = String::new();
    let passed = &facts["saetze"]["bestanden"];
    let bad = |id: &str| list(&part["quality"]["items"]).iter().any(|q| q["id"] == id && q["ok"] == false);
    let mut card = |v: String, text: &str, warn: bool| {
        let _ = write!(o, "<div class=\"card{}\"><b>{v}</b><span>{text}</span></div>", if warn { " w" } else { "" });
    };
    let known = |id: &str| finding(part, id).is_some_and(|x| x["certainty"]["level"] != "none");
    if passed.is_object() {
        let a = &facts["abdeckung"]["autosomen"];
        card(format!("{}x", l.num(f(&a["mittel"]), 1)), l.t("mittlere Abdeckung der Autosomen", "mean coverage of the autosomes"), bad("coverage"));
        card(l.pct(&a["anteil_ab"]["20"], 1), l.t("der Stellen ab 20x", "of positions from 20x"), false);
        card(l.pct(&passed["anteil_hauptzeilen_mit_ort"], 1), l.t("der Reads mit Ort", "of reads placed"), bad("mapped"));
        let dup = f(&passed["duplikate_hauptzeilen"]) / f(&passed["hauptzeilen"]).max(1.0);
        card(if known("duplicates") { l.pct(&json!(dup), 1) } else { "-".into() }, l.t("Duplikate", "duplicates"), bad("duplicates"));
        let sex = facts["abdeckung"]["geschlecht"]["deutung"].as_str().unwrap_or("");
        card(if matches!(sex, "XX" | "XY") { sex.into() } else { "?".into() }, l.t("Geschlechtschromosomen", "sex chromosomes"), sex == "unklar");
        card(if known("foreign-dna") { l.pct(&facts["fingerabdruck"]["verunreinigung"]["anteil"], 2) } else { "-".into() }, l.t("fremde DNA", "foreign DNA"), bad("foreign"));
    }
    card(l.pct(&facts["qualitaet"]["anteil_q30"], 1), l.t("der Basen ab Q30", "of bases from Q30"), bad("q30"));
    let tel = facts["lesequalitaet"]["telomer"]["laenge_kb"].as_f64().filter(|_| facts["abdeckung"]["geschlecht"]["deutung"] != "unbekannt");
    card(tel.map_or("-".into(), |k| format!("{} kb", l.num(k, 2))), l.t("Telomerlänge (Schätzung)", "telomere length (estimate)"), false);
    let mut o = format!("<div class=\"cards\">{o}</div>");

    let _ = write!(o, "<h2>{}</h2><div class=\"panel\"><ul class=\"find\">", l.t("Kernaussagen", "Key findings"));
    for x in list(&part["findings"]) {
        let _ = write!(o, "<li><span class=\"lv {}\"></span>{}</li>", x["certainty"]["level"].as_str().unwrap_or(""), l.msg(&x["text"]));
    }
    let _ = write!(o, "</ul></div><p class=\"note\"><span class=\"lv certain\"></span>{} &nbsp; <span class=\"lv partial\"></span>{} &nbsp; <span class=\"lv none\"></span>{}</p>", l.t("sicher", "certain"), l.t("eingeschränkt", "limited"), l.t("nicht bestimmbar", "not determined"));

    let rows: Vec<Vec<String>> = list(&part["quality"]["items"])
        .iter()
        .map(|q| {
            let ok = q["ok"] != false;
            vec![l.msg(&q["label"]), l.msg(&q["requirement"]), l.num(f(&q["value"]), 2), format!("<span class=\"{}\">{}</span>", if ok { "ok" } else { "warn" }, if ok { l.t("erfüllt", "met") } else { l.t("nicht erfüllt", "not met") })]
        })
        .collect();
    let _ = write!(o, "<h2>{}</h2>{}", l.t("Qualität des Laufs", "Run quality"), table(&[l.t("Kennzahl", "Measure"), l.t("Anforderung", "Requirement"), l.t("Wert", "Value"), l.t("Prüfung", "Check")], 2, &rows));
    if !list(&part["meaning"]).is_empty() {
        let text: String = list(&part["meaning"]).iter().map(|m| format!("<p>{}</p>", l.msg(m))).collect();
        let _ = write!(o, "<h2>{}</h2><div class=\"panel prose\">{text}</div>", l.t("Bedeutung", "Meaning"));
    }

    if passed.is_object() {
        o += &fig(l.t("Das Genom auf einen Blick", "The genome at a glance"), karyogram(l, facts), l.t("Jedes Feld steht für 1 Mio. Basen; die Farbe zeigt die Abdeckung im Verhältnis zum Mittel der Autosomen (1 = zwei Kopien). Rechts die mittlere Abdeckung des Chromosoms. Ohne Reads bleiben vor allem die unbekannten Abschnitte der Referenz.", "Each cell stands for 1 million bases; the colour shows the coverage relative to the mean of the autosomes (1 = two copies). On the right the mean coverage of the chromosome. Cells without reads are mostly unknown stretches of the reference."));
        let a = &facts["abdeckung"]["autosomen"];
        let zero = 1.0 - f(&a["anteil_ab"]["1"]);
        let note = format!("{} {} {}", l.t("Alle Stellen der Autosomen, ohne Duplikate. Nicht gezeigt sind die Stellen ohne Read:", "All positions of the autosomes, without duplicates. Not shown are the positions without a read:"), l.pct(&json!(zero), 1), l.t("(die Lücken der Referenz eingerechnet).", "(gaps of the reference included)."));
        o += &fig(l.t("Verteilung der Abdeckung", "Distribution of the coverage"), coverage_chart(l, facts), &note);
    }
    o += &fig(l.t("Lesequalität", "Read quality"), quality_chart(l, facts), l.t("Q30 heißt: im Mittel ein Lesefehler auf 1.000 Basen. Gegen Ende des Reads sinkt die Qualität üblicherweise.", "Q30 means one reading error in 1,000 bases on average. The quality usually drops towards the end of the read."));
    if passed.is_object() {
        o += &fig(l.t("Insertgröße", "Insert size"), insert_chart(l, facts), &format!("{} {}. {}", l.int(&facts["insertgroesse"]["kennzahlen"]["n"]), l.t("Paare mit beiden Reads auf demselben Chromosom", "pairs with both reads on the same chromosome"), l.t("Länge des DNA-Stücks zwischen den äußeren Enden eines Paars.", "Length of the DNA fragment between the outer ends of a pair.")));
        if known("ancestry") {
            let items: Vec<(String, f64)> = list(&facts["fingerabdruck"]["herkunft"]).iter().map(|h| (l.msg(&json!({"key": format!("pop-{}", h["population"].as_str().unwrap_or(""))})).replace("&amp;", "&"), 100.0 * f(&h["anteil"]))).collect();
            o += &fig(l.t("Ähnlichkeit zu den Vergleichsgruppen", "Similarity to the reference groups"), bars(l, 230.0, &items, 1, l.t("Gruppe in gnomAD v4.1", "Group in gnomAD v4.1"), l.t("Anteil (%)", "Share (%)"), None), l.t("Schätzung aus häufigen SNVs. Keine Aussage über Abstammung oder Identität.", "Estimate from common SNVs. Not a statement on descent or identity."));
        }
    }
    let limits: String = list(&part["limits"]).iter().map(|x| format!("<li>{}</li>", l.msg(&x["text"]))).collect();
    let _ = write!(o, "<h2>{}</h2><div class=\"panel prose\"><ul>{limits}</ul></div>", l.t("Grenzen", "Limits"));
    o
}

fn details_tab(l: &Lang, facts: &Value, part: &Value) -> String {
    let mut o = String::new();
    let passed = &facts["saetze"]["bestanden"];
    let mut section = |title: &str, body: String| {
        if !body.is_empty() {
            let _ = write!(o, "<h2>{title}</h2>{body}");
        }
    };
    if passed.is_object() {
        // how the automatic statements came about
        let g = &facts["abdeckung"]["geschlecht"];
        let r = |v: &Value| v.as_f64().map_or("-".into(), |x| l.num(x, 3));
        let usual = |k: &str, mean: &str| if g[k].is_null() { &g[mean] } else { &g[k] };
        let v = &facts["fingerabdruck"]["verunreinigung"];
        let mut rows = vec![
            vec![l.t("Referenzgenom", "Reference genome").into(), esc(facts["referenz"].as_str().unwrap_or(l.t("unbekannt", "unknown"))), l.t("Namen und Längen der Chromosomen im Kopf der Datei", "names and lengths of the chromosomes in the file header").into()],
            vec![l.t("Geschlechtschromosomen", "Sex chromosomes").into(), esc(if g["deutung"] == "unklar" { l.t("unklar", "unclear") } else if g["deutung"] == "unbekannt" { l.t("nicht bestimmbar", "cannot be determined") } else { g["deutung"].as_str().unwrap_or("-") }), format!("X {} · Y {} {}", r(usual("x_ueblich", "x_zu_autosomen")), r(usual("y_ueblich", "y_zu_autosomen")), l.t("im Verhältnis zu den Autosomen", "relative to the autosomes"))],
        ];
        if v.is_object() {
            rows.push(vec![l.t("Fremde DNA", "Foreign DNA").into(), l.pct(&v["anteil"], 2), format!("{} {}; {} {}; {} {}", l.int(&v["an_herkunft_angepasst"]["stellen"]), l.t("Stellen", "sites"), l.t("Abstand der Log-Likelihood zu 0 %", "log-likelihood distance to 0 %"), l.num(f(&v["an_herkunft_angepasst"]["log_likelihood_abstand"]), 1), l.t("Lesefehler", "read error"), l.pct(&v["lesefehler"], 3))]);
            if v["bereich"].is_array() {
                rows.push(vec![l.t("Fremde DNA, 95-%-Bereich", "Foreign DNA, 95 % range").into(), format!("{} {} {}", l.pct(&v["bereich"][0], 2), l.t("bis", "to"), l.pct(&v["bereich"][1], 2)), l.t("Zufall der gezählten Basen und 3 % des Werts für das Modell", "chance in the counted bases and 3 % of the value for the model").into()]);
            }
            let kin = &v["verwandte"];
            if kin.is_object() {
                rows.push(vec![l.t("Fremde DNA, falls von Elternteil, Kind oder Geschwistern", "Foreign DNA if from a parent, child or sibling").into(), l.pct(&kin["anteil"], 2), format!("{}; {} {}", match kin["deutung"].as_str() {
                    Some("erkannt") => l.t("die Genotypen sprechen für einen nahen Verwandten", "the genotypes point to a close relative"),
                    Some("moeglich") => l.t("an den Reads nicht zu unterscheiden", "the reads cannot tell"),
                    _ => l.t("die Genotypen sprechen dagegen", "the genotypes speak against it"),
                }, l.t("Abstand der Log-Likelihood", "log-likelihood distance"), l.num(f(&kin["log_likelihood_gewinn"]), 1))]);
            }
            let most = list(&v["mit_zwei_herkuenften"]["herkunft_fremd"]).iter().max_by(|a, b| f(&a["anteil"]).total_cmp(&f(&b["anteil"])));
            if let Some(m) = most {
                rows.push(vec![l.t("Herkunft der fremden DNA", "Ancestry of the foreign DNA").into(), l.msg(&json!({"key": format!("pop-{}", m["population"].as_str().unwrap_or(""))})), l.t("eigene Herkunft für beide Personen erklärt die Allele deutlich besser", "an ancestry of its own for each person explains the alleles much better").into()]);
            }
            rows.push(vec![l.t("Fremde DNA ohne Anpassung an die Herkunft", "Foreign DNA without adapting to ancestry").into(), l.pct(&v["mit_gesamtfrequenz"]["anteil"], 2), l.t("Allelfrequenzen über alle Gruppen von gnomAD", "allele frequencies over all gnomAD groups").into()]);
            let fp = &facts["fingerabdruck"];
            rows.push(vec![l.t("Fingerabdruck", "Fingerprint").into(), format!("{} / {}", l.int(&fp["autosomen"]["bestimmt"]), l.int(&fp["stellen"])), format!("{} {}; {} {}", l.t("autosomale Stellen mit Genotyp; mittlere Tiefe", "autosomal sites with a genotype; median depth"), l.int(&fp["mediantiefe"]), l.t("gemischterbig", "heterozygous"), l.pct(&fp["autosomen"]["gemischt_anteil"], 1))]);
        }
        section(l.t("Automatische Entscheidungen", "Automatic decisions"), table(&[l.t("Frage", "Question"), l.t("Ergebnis", "Result"), l.t("Grundlage", "Basis")], 9, &rows));

        let a = &facts["abdeckung"]["autosomen"]["anteil_ab"];
        let fr = &facts["abdeckung"]["fragmente"];
        let mut rows = vec![vec![l.t("je Read", "per read").to_string(), format!("{}x", l.num(f(&facts["abdeckung"]["autosomen"]["mittel"]), 2)), l.pct(&a["1"], 1), l.pct(&a["10"], 1), l.pct(&a["20"], 1), l.pct(&a["30"], 1)]];
        if fr.is_object() {
            let a = &fr["anteil_ab"];
            rows.push(vec![l.t("je Fragment (Überlappung einmal gezählt)", "per fragment (overlap counted once)").into(), format!("{}x", l.num(f(&fr["mittel"]), 2)), l.pct(&a["1"], 1), l.pct(&a["10"], 1), l.pct(&a["20"], 1), l.pct(&a["30"], 1)]);
        }
        section(l.t("Abdeckung der Autosomen", "Coverage of the autosomes"), table(&[l.t("Zählweise", "Counted"), l.t("Mittel", "Mean"), "≥ 1x", "≥ 10x", "≥ 20x", "≥ 30x"], 1, &rows));

        let mean = f(&facts["abdeckung"]["autosomen"]["mittel"]);
        if mean > 0.0 {
            let items: Vec<(String, f64)> = main_contigs(facts).iter().map(|c| (short(c), f(&c["mittel"]) / mean)).collect();
            section(l.t("Abdeckung je Chromosom", "Coverage per chromosome"), format!("<div class=\"panel fig\">{}<p class=\"note\">{}</p></div>", bars(l, 250.0, &items, 2, l.t("Chromosom", "Chromosome"), l.t("Verhältnis zu den Autosomen", "Ratio to the autosomes"), Some(1.0)), l.t("1 (gestrichelt) heißt zwei Kopien. Bei XY liegen X und Y nahe 0,5; Y liegt oft darunter, weil große Teile von Y nicht eindeutig zuzuordnen sind.", "1 (dashed) means two copies. In XY, X and Y lie near 0.5; Y is often lower, because much of Y cannot be placed uniquely.")));
        }
        let rows: Vec<Vec<String>> = list(&facts["abdeckung"]["contigs"])
            .iter()
            .filter(|c| matches!(c["gruppe"].as_str(), Some("autosom" | "geschlecht" | "mito")))
            .map(|c| {
                let len = f(&c["laenge"]).max(1.0);
                vec![esc(c["name"].as_str().unwrap_or("")), l.int(&c["laenge"]), l.int(&c["reads"]), l.int(&c["duplikate"]), c["mapq_mittel"].as_f64().map_or("-".into(), |x| l.num(x, 1)), format!("{}x", l.num(f(&c["mittel"]), 2)), l.pct(&json!(f(&c["stellen_ab"][0]) / len), 1), l.pct(&json!(f(&c["stellen_ab"][2]) / len), 1)]
            })
            .collect();
        section("", table(&[l.t("Chromosom", "Chromosome"), l.t("Basen", "Bases"), "Reads", l.t("Duplikate", "Duplicates"), "MAPQ", l.t("Mittel", "Mean"), "≥ 1x", "≥ 20x"], 1, &rows));

        let rows: Vec<Vec<String>> = [
            ("gesamt", "alle Datensätze", "all records", "gesamt"),
            ("hauptzeilen", "Hauptzeilen (ein Satz je Read)", "primary (one record per read)", "gesamt"),
            ("ergaenzend", "ergänzende Alignments", "supplementary", "gesamt"),
            ("sekundaer", "weitere Orte", "secondary", "gesamt"),
            ("hauptzeilen_mit_ort", "Hauptzeilen mit Ort", "primary mapped", "hauptzeilen"),
            ("duplikate_hauptzeilen", "Duplikate unter den Hauptzeilen", "primary duplicates", "hauptzeilen"),
            ("richtiges_paar", "richtige Paare", "properly paired", "aus_paaren"),
            ("beide_mit_ort", "beide Reads mit Ort", "both reads mapped", "aus_paaren"),
            ("nur_selbst_mit_ort", "nur ein Read mit Ort", "singletons", "aus_paaren"),
            ("partner_auf_anderem_contig", "Partner auf anderem Contig", "mate on another contig", "aus_paaren"),
        ]
        .iter()
        .map(|(k, de, en, of)| vec![l.t(de, en).to_string(), l.int(&passed[k]), l.pct(&json!(f(&passed[k]) / f(&passed[of]).max(1.0)), 3)])
        .chain([vec![l.t("Prüfung des Geräts nicht bestanden", "failed the check of the instrument").to_string(), l.int(&facts["saetze"]["nicht_bestanden"]["gesamt"]), String::new()]])
        .collect();
        section(l.t("Datensätze nach Art", "Records by kind"), table(&[l.t("Art (Zählung wie samtools flagstat)", "Kind (counted like samtools flagstat)"), l.t("Anzahl", "Count"), l.t("Anteil", "Share")], 1, &rows));
        section(l.t("Sicherheit des Orts (MAPQ)", "Certainty of the place (MAPQ)"), format!("<div class=\"panel fig\">{}<p class=\"note\">{}</p></div>", mapq_chart(l, facts), l.t("Hauptzeilen mit Ort, ohne Duplikate. MAPQ 0 heißt: Der Read passt an mehrere Orte gleich gut.", "Primary mapped reads without duplicates. MAPQ 0 means that the read fits several places equally well.")));
        let e = &facts["fehler"];
        let len = &facts["read_laenge"]["kennzahlen"];
        section(l.t("Reads und Basen", "Reads and bases"), table(&[], 1, &[
            vec![l.t("Read-Länge, Median (5 bis 95 %)", "Read length, median (5 to 95 %)").into(), format!("{} ({}-{})", l.int(&len["median"]), l.int(&len["p05"]), l.int(&len["p95"]))],
            vec![l.t("ausgerichtete Basen", "aligned bases").into(), l.int(&e["ausgerichtete_basen"])],
            vec![l.t("Fehlpaarungen je Base", "mismatches per base").into(), l.pct(&e["rate"], 3)],
            vec![l.t("Fehlerrate mit Indels (wie samtools stats)", "error rate with indels (like samtools stats)").into(), l.pct(&e["rate_wie_samtools"], 3)],
            vec![l.t("eingefügte / fehlende Basen", "inserted / deleted bases").into(), format!("{} / {}", l.int(&e["insertierte_basen"]), l.int(&e["deletierte_basen"]))],
            vec![l.t("abgeschnittene Basen (soft clip)", "clipped bases (soft clip)").into(), l.int(&e["soft_clip_basen"])],
        ]));
    }
    let mates = list(&facts["lesequalitaet"]["reads"]);
    let gc = gc_chart(l, facts);
    if !gc.is_empty() {
        section(l.t("GC-Anteil der Reads", "GC content of the reads"), format!("<div class=\"panel fig\">{gc}</div>"));
    }
    let content: String = mates.iter().enumerate().take(2).map(|(i, m)| base_chart(l, m, &format!("Read {}", i + 1))).collect();
    if !content.is_empty() {
        section(l.t("Basen je Zyklus", "Bases per cycle"), format!("<div class=\"panel fig\">{content}</div>"));
    }
    let rows: Vec<Vec<String>> = mates
        .iter()
        .enumerate()
        .flat_map(|(i, m)| list(&m["adapter"]).iter().map(move |a| (i, m, a)))
        .map(|(i, m, a)| vec![format!("Read {}", i + 1), esc(a["name"].as_str().unwrap_or("")), esc(a["anfang"].as_str().unwrap_or("")), l.int(&a["reads"]), l.pct(&json!(f(&a["reads"]) / f(&m["reads"]).max(1.0)), 3)])
        .collect();
    if !rows.is_empty() {
        section(l.t("Adapter in den Reads", "Adapters in the reads"), table(&["Read", "Adapter", l.t("Anfang", "Start"), l.t("Reads damit", "Reads with it"), l.t("Anteil", "Share")], 3, &rows));
    }
    let repeated = repeats_chart(l, mates);
    if !repeated.is_empty() {
        section(l.t("Wiederholte Reads", "Repeated reads"), format!("<div class=\"panel fig\">{repeated}<p class=\"note\">{}</p></div>", l.t("Verglichen werden die ersten 50 Basen. Bei großen Dateien ist es eine Schätzung aus einer Stichprobe über die ganze Datei.", "The first 50 bases are compared. For large files this is an estimate from a sample over the whole file.")));
    }
    let rows: Vec<Vec<String>> = mates
        .iter()
        .enumerate()
        .flat_map(|(i, m)| list(&m["wiederholungen"]["haeufig"]).iter().take(20).map(move |a| (i, a)))
        .map(|(i, a)| vec![format!("Read {}", i + 1), esc(a["sequenz"].as_str().unwrap_or("")), match a["herkunft"].as_str() { Some("telomere") => l.t("Telomer", "telomere").into(), Some(x) => esc(x), None => "-".into() }, l.pct(&a["anteil"], 2)])
        .collect();
    if !rows.is_empty() {
        section(l.t("Häufige Sequenzen", "Frequent sequences"), table(&["Read", l.t("Erste Basen", "First bases"), l.t("Vermutliche Herkunft", "Probable origin"), l.t("Anteil", "Share")], 3, &rows));
    }
    let rows: Vec<Vec<String>> = RATINGS
        .iter()
        .filter(|_| mates.iter().any(|m| m["bewertung"].is_object()))
        .map(|(id, de, en, kind)| {
            let mut row = vec![l.t(de, en).to_string()];
            for m in mates {
                let r = &m["bewertung"][*id];
                let word = match r["bewertung"].as_str() {
                    Some("gut") => l.t("gut", "pass"),
                    Some("auffaellig") => l.t("auffällig", "warn"),
                    Some("schlecht") => l.t("schlecht", "fail"),
                    _ => "-",
                };
                let v = match (r["wert"].as_f64(), kind) {
                    (None, _) => String::new(),
                    (Some(_), '%') => format!(" ({})", l.pct(&r["wert"], 2)),
                    (Some(v), 'n') => format!(" ({})", l.num(v, 0)),
                    (Some(v), _) => format!(" ({})", l.num(v, 1)),
                };
                row.push(format!("{word}{v}"));
            }
            row
        })
        .collect();
    if !rows.is_empty() {
        let mut head = vec![l.t("Punkt", "Item").to_string()];
        head.extend((1..=mates.len()).map(|i| format!("Read {i}")));
        let head: Vec<&str> = head.iter().map(|s| s.as_str()).collect();
        section(l.t("Lesequalität nach den Grenzen von FastQC", "Read quality by the limits of FastQC"), format!("{}<p class=\"note\">{}</p>", table(&head, 1, &rows), l.t("Die Grenzen gelten für beliebige Bibliotheken. Bei ganzen Genomen ist eine Auffälligkeit bei Read-Längen oder GC-Anteil üblich und kein Mangel.", "The limits are made for any library. For whole genomes a warning on read lengths or GC content is common and no defect.")));
    }
    if let Some(t) = facts["lesequalitaet"]["telomer"].as_object() {
        let n: f64 = mates.iter().map(|m| f(&m["telomerisch_ab_k"])).sum();
        section(l.t("Telomere", "Telomeres"), table(&[], 1, &[
            vec![format!("{} {} {}", l.t("Reads mit mindestens", "Reads with at least"), l.int(&t["k"]), l.t("Wiederholungen von TTAGGG", "repeats of TTAGGG")), l.num(n, 0)],
            vec![l.t("Reads mit 48 bis 52 % GC (Bezug)", "Reads with 48 to 52 % GC (reference)").into(), l.num(mates.iter().map(|m| f(&m["gc_48_52"])).sum(), 0)],
            vec![l.t("geschätzte Länge", "estimated length").into(), t["laenge_kb"].as_f64().map_or("-".into(), |k| format!("{} kb", l.num(k, 2)))],
        ]));
    }
    let h = &facts["kopf"];
    if h.is_object() {
        let text = |v: &Value| esc(v.as_str().unwrap_or("-"));
        let mut rows = vec![
            vec![l.t("Sortierung", "Sort order").into(), text(&h["hd"]["SO"])],
            vec![l.t("Contigs / Basen der Referenz", "Contigs / bases of the reference").into(), format!("{} / {}", l.int(&h["contigs"]), l.int(&h["laenge"]))],
            vec![l.t("Größe der Datei (Bytes)", "Size of the file (bytes)").into(), l.int(&facts["datei"]["bytes"])],
        ];
        let tags: Vec<&str> = list(&facts["tags"]).iter().filter_map(|t| t["tag"].as_str()).collect();
        rows.push(vec![l.t("Zusatzfelder", "Optional fields").into(), esc(&tags.join(" "))]);
        section(l.t("Kopf der Datei", "File header"), table(&[], 1, &rows));
        let rows: Vec<Vec<String>> = list(&h["lesegruppen"]).iter().map(|g| vec![text(&g["ID"]), text(&g["SM"]), text(&g["LB"]), text(&g["PL"]), text(&g["PU"])]).collect();
        if !rows.is_empty() {
            section(l.t("Lesegruppen", "Read groups"), table(&["ID", l.t("Probe", "Sample"), l.t("Bibliothek", "Library"), l.t("Plattform", "Platform"), l.t("Lauf und Spur", "Run and lane")], 9, &rows));
        }
        // the same program often runs once per part: name each version once
        let mut programs: Vec<(String, String, usize)> = Vec::new();
        for p in list(&h["programme"]) {
            let (n, v) = (p["PN"].as_str().or(p["ID"].as_str()).unwrap_or("-").to_string(), p["VN"].as_str().unwrap_or("-").to_string());
            match programs.iter_mut().find(|x| x.0 == n && x.1 == v) {
                Some(x) => x.2 += 1,
                None => programs.push((n, v, 1)),
            }
        }
        let rows: Vec<Vec<String>> = programs.iter().map(|(n, v, k)| vec![esc(n), esc(v), k.to_string()]).collect();
        if !rows.is_empty() {
            section(l.t("Programme, die die Datei erzeugt haben", "Programs that made the file"), table(&[l.t("Programm", "Program"), "Version", l.t("Läufe", "Runs")], 2, &rows));
        }
    }
    section(l.t("Methode", "Method"), format!("<div class=\"panel prose\"><p>{}</p></div>", l.msg(&part["method"]["text"])));
    let refs: String = list(&part["references"])
        .iter()
        .map(|r| {
            let link = r["doi"].as_str().map(|d| format!("https://doi.org/{d}")).or_else(|| r["url"].as_str().map(|u| u.to_string())).unwrap_or_default();
            let link = esc(&link);
            format!("<li>{} <a href=\"{link}\">{link}</a></li>", esc(r["apa"].as_str().unwrap_or("")))
        })
        .collect();
    section(l.t("Literatur", "References"), format!("<div class=\"panel prose\"><ul>{refs}</ul></div>"));
    o.replace("<h2></h2>", "")
}

/// The page. `first_de`: opens in German.
pub fn page(facts: &Value, part: &Value, first_de: bool) -> String {
    let sample = esc(part["head"]["sample"].as_str().unwrap_or(""));
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500));
    let on = |b: bool| if b { " checked" } else { "" };
    let mut o = format!(
        "<!DOCTYPE html>\n<html lang=\"{}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>qc-wgs · {sample}</title>\n<style>{css}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<div class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>qc-wgs</i></div><nav class=\"lang seg\"><label for=\"L-en\">English</label><label for=\"L-de\">Deutsch</label></nav></div></div>\n",
        if first_de { "de" } else { "en" },
        on(!first_de),
        on(first_de)
    );
    for de in [false, true] {
        let l = Lang { de, messages: part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string() };
        let reads = if facts["saetze"].is_object() { l.int(&facts["saetze"]["bestanden"]["hauptzeilen"]) } else { l.num(list(&facts["lesequalitaet"]["reads"]).iter().map(|m| f(&m["reads"])).sum(), 0) };
        let code = if de { "de" } else { "en" };
        let _ = writeln!(
            o,
            "<main class=\"l-{code}\" lang=\"{code}\"><div class=\"ruo\">{}</div><div class=\"eyebrow\">{}</div><h1>{sample}</h1><div class=\"head\"><div class=\"w2\"><span>{}</span><b>{}</b></div><div><span>{}</span><b>{}</b></div><div><span>Reads</span><b>{reads}</b></div></div><nav class=\"tabs seg\"><label for=\"T-r\">{}</label><label for=\"T-d\">Details</label></nav><section class=\"tab-r\">{}</section><section class=\"tab-d\">{}</section><footer><p>qc-wgs {} · <a href=\"{REPO}\">{REPO}</a></p><p>{}</p></footer></main>",
            l.msg(&part["head"]["notice"]),
            l.msg(&part["head"]["title"]),
            l.t("Datei", "File"),
            esc(&file_name(facts)),
            l.t("Referenzgenom", "Reference genome"),
            esc(facts["referenz"].as_str().unwrap_or("-")),
            l.t("Ergebnis", "Result"),
            result_tab(&l, facts, part),
            details_tab(&l, facts, part),
            env!("CARGO_PKG_VERSION"),
            l.t("Alles auf dieser Seite wurde auf diesem Rechner berechnet; sie lädt nichts aus dem Netz.", "Everything on this page was computed on this computer; it loads nothing from the network."),
        );
    }
    let _ = writeln!(o, "<script>{JS}</script></body></html>");
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_in_both_languages() {
        let l = |de| Lang { de, messages: String::new() };
        assert_eq!(l(true).num(1_234_567.891, 2), "1.234.567,89");
        assert_eq!(l(false).num(1_234_567.891, 2), "1,234,567.89");
        assert_eq!(l(true).num(-0.001, 1), "0,0");
        assert_eq!(l(false).num(-1234.0, 0), "-1,234");
    }

    /// house rule: no dashes as punctuation in texts for people
    #[test]
    fn no_long_dashes() {
        for text in [CSS, include_str!("html.rs"), include_str!("main.rs")] {
            assert!(!text.contains('\u{2013}') && !text.contains('\u{2014}'));
        }
    }

    #[test]
    fn axis_steps_are_round() {
        assert_eq!(step(50.0, 4.0), 20.0);
        assert_eq!(step(3.0, 4.0), 1.0);
        assert_eq!(step(100.0, 4.0), 50.0);
    }
}
