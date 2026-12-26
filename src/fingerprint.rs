//! Allele an festen, häufigen SNV-Stellen zählen: Grundlage für den Proben-Fingerabdruck (wie
//! Somalier), das Geschlecht aus der Heterozygotie auf X und die Schätzung fremder DNA in der
//! Probe (wie VerifyBamID).
//!
//! Die Stellen kommen aus einer Tabelle (`contig`, Position ab 1, Ref, Alt, Allelfrequenz
//! gesamt, dann je Population). Gezählt wird beim Durchlauf über die nach Ort sortierte BAM:
//! Für jeden Satz werden die Stellen in seinen ausgerichteten Stücken angesehen. Weil die Sätze
//! nach Ort kommen, liegen alle Stellen vor dem Anfang des aktuellen Satzes hinter uns; ein
//! Zeiger je Contig genügt.

/// Die mitgelieferte Tabelle: häufige SNVs aus gnomAD v4.1 Genomen (CC0), siehe Handbuch
/// `verfahren/fingerabdruck.md`.
pub const PANEL: &str = include_str!("../data/sites_gnomad41.tsv");

/// Kennung der Tabelle: Nur Fingerabdrücke derselben Tabelle lassen sich vergleichen.
pub const PANEL_ID: &str = "gnomad41-12721";

/// Dieselben Stellen auf GRCh37 (Chain von UCSC, jedes Allel an der Sequenz geprüft,
/// `tools/lift_panel.py`).
pub const PANEL_GRCH37: &str = include_str!("../data/sites_grch37.tsv");

/// Orte der ALT- und Patch-Sequenzen auf den Chromosomen von GRCh38.
const ALT_REGIONS: &str = include_str!("../data/alt_regions_grch38.tsv");

/// Referenzgenom, an den Längen von Chromosom 1 und 2 erkannt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Build {
    Grch37,
    Grch38,
}

impl Build {
    pub fn detect(contigs: &[(String, u64)]) -> Option<Build> {
        let has = |name: &str, len: u64| contigs.iter().any(|(n, l)| *l == len && same_contig(n, name));
        if has("chr1", 248_956_422) || has("chr2", 242_193_529) || has("chr20", 64_444_167) {
            Some(Build::Grch38)
        } else if has("chr1", 249_250_621) || has("chr2", 243_199_373) || has("chr20", 63_025_520) {
            Some(Build::Grch37)
        } else {
            None
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Build::Grch37 => "GRCh37",
            Build::Grch38 => "GRCh38",
        }
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    }
}

/// Mindest-MAPQ eines Satzes, dessen Basen zählen (wie Somalier: 20).
pub const MIN_MAPQ: u8 = 20;
/// Mindest-Basenqualität (wie Somalier: 20).
pub const MIN_BASEQ: u8 = 20;

/// Ab so vielen wartenden Basen werden die entfernt, an denen die Datei schon vorbei ist.
const TIDY: usize = 1 << 14;

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;
const SUPPLEMENTARY: u16 = 0x800;

/// Eine Stelle der Tabelle.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub contig: String,
    /// Position ab 0.
    pub pos: u64,
    pub reference: u8,
    pub alt: u8,
    /// Allelfrequenz des Alt-Allels, gesamt und je Population (Reihenfolge wie im Kopf).
    pub af: f64,
    pub pop_af: Vec<f64>,
}

/// Gezählte Basen an einer Stelle.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts {
    pub reference: u32,
    pub alt: u32,
    pub other: u32,
}

/// Die Stellen und ihre Zähler.
#[derive(Debug, Clone)]
pub struct Fingerprint {
    pub sites: Vec<Site>,
    /// Namen der Populationen aus dem Kopf der Tabelle.
    pub populations: Vec<String>,
    pub counts: Vec<Counts>,
    /// Je Stelle: Reads, die nur wegen ihrer MAPQ nicht zählen.
    pub low: Vec<u32>,
    /// Je Stelle ihr Platz in der Tabelle, aus der sie kommt.
    pub order: Vec<usize>,
    /// Je Contig-Nummer der BAM: Bereich der Stellen in `sites` (nach Ort sortiert).
    by_tid: Vec<(usize, usize)>,
    /// Je Contig-Nummer: erste Stelle, die noch vor uns liegen kann.
    cursor: Vec<usize>,
    /// Basen des ersten Reads eines Paars an Stellen, die auch der zweite abdecken kann.
    waiting: std::collections::HashMap<(u64, usize), Base>,
    /// Größe von `waiting`, ab der Vergangenes entfernt wird.
    tidy_at: usize,
    /// Je Fragment nur eine Base je Stelle.
    per_fragment: bool,
}

/// Gezählte Base eines wartenden Reads: Ref, Alt oder eine andere.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Base {
    Reference,
    Alt,
    Other,
}

/// Stellen der Tabelle, an denen die Basen zu keinem Genotyp passen, weil Reads von anderswo
/// dazukommen oder fehlen: auffällig bei den sieben GIAB-Proben und noch einmal bei vier anderen
/// Personen aus dem 1000-Genomes-Projekt, oder (chr5) bei allen elf halb und halb, obwohl die
/// GIAB-Genotypen reinerbig sind. Sie zählen nicht (`QC_WGS_ALL_SITES=1`: doch).
const UNRELIABLE: [(&str, u64); 8] = [
    ("chr1", 32500567),
    ("chr3", 96005134),
    ("chr3", 184503076),
    ("chr5", 4003255),
    ("chr10", 125502786),
    ("chr12", 40504943),
    ("chr18", 77507582),
    ("chr22", 24003209),
];

/// 4-Bit-Code der BAM zu Base.
const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn same_contig(a: &str, b: &str) -> bool {
    a == b || a.strip_prefix("chr").unwrap_or(a) == b.strip_prefix("chr").unwrap_or(b)
}

impl Fingerprint {
    /// Liest die Tabelle. Zeilen mit `#` am Anfang sind Kopf; die Kopfzeile
    /// `#contig pos ref alt af <pop>...` nennt die Populationen.
    pub fn parse(text: &str) -> Result<(Vec<Site>, Vec<String>), String> {
        let mut sites = Vec::new();
        let mut populations = Vec::new();
        for (n, line) in text.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            if let Some(head) = line.strip_prefix('#') {
                let cols: Vec<&str> = head.split('\t').collect();
                if cols.len() > 5 && cols[0] == "contig" {
                    populations = cols[5..].iter().map(|s| s.to_string()).collect();
                }
                continue;
            }
            let c: Vec<&str> = line.split('\t').collect();
            let bad = || format!("Zeile {}: {line}", n + 1);
            if c.len() < 5 || c[2].len() != 1 || c[3].len() != 1 {
                return Err(bad());
            }
            let pos: u64 = c[1].parse().map_err(|_| bad())?;
            if pos == 0 {
                return Err(bad());
            }
            let af: f64 = c[4].parse().map_err(|_| bad())?;
            let pop_af = c[5..]
                .iter()
                .map(|x| x.parse::<f64>().map_err(|_| bad()))
                .collect::<Result<Vec<_>, _>>()?;
            sites.push(Site {
                contig: c[0].to_string(),
                pos: pos - 1,
                reference: c[2].as_bytes()[0].to_ascii_uppercase(),
                alt: c[3].as_bytes()[0].to_ascii_uppercase(),
                af,
                pop_af,
            });
        }
        Ok((sites, populations))
    }

    /// Die mitgelieferte Tabelle für die Contigs einer BAM (GRCh38).
    pub fn builtin(contigs: &[String]) -> Self {
        Self::builtin_for(contigs, Build::Grch38)
    }

    /// Die mitgelieferte Tabelle für ein Referenzgenom. Auf GRCh37 fehlen die wenigen Stellen, die
    /// sich nicht übertragen lassen; sie bleiben mit Zählung 0 in der Liste, damit der
    /// Fingerabdruck beider Genome dieselben Plätze hat.
    pub fn builtin_for(contigs: &[String], build: Build) -> Self {
        let (mut sites, pops) = Self::parse(PANEL).expect("mitgelieferte Tabelle ist gültig");
        let unreliable: Vec<usize> = if std::env::var("QC_WGS_ALL_SITES").is_ok_and(|v| v == "1") {
            Vec::new()
        } else {
            (0..sites.len()).filter(|&i| UNRELIABLE.contains(&(sites[i].contig.as_str(), sites[i].pos + 1))).collect()
        };
        if build == Build::Grch37 {
            let lifted: std::collections::HashMap<(&str, u64), (&str, u64, &str)> = PANEL_GRCH37
                .lines()
                .filter(|l| !l.starts_with('#'))
                .filter_map(|l| {
                    let c: Vec<&str> = l.split('\t').collect();
                    Some(((*c.first()?, c.get(1)?.parse().ok()?), (*c.get(2)?, c.get(3)?.parse().ok()?, *c.get(4)?)))
                })
                .collect();
            for s in sites.iter_mut() {
                match lifted.get(&(s.contig.as_str(), s.pos + 1)) {
                    Some(&(_, pos, strand)) => {
                        s.pos = pos - 1;
                        if strand == "-" {
                            s.reference = complement(s.reference);
                            s.alt = complement(s.alt);
                        }
                    }
                    // hinter dem Ende jedes Contigs: wird nie getroffen
                    None => s.pos = u64::MAX,
                }
            }
        }
        // wie die nicht übertragbaren: hinter dem Ende jedes Contigs, mit ihrem Platz in der Liste
        for i in unreliable {
            sites[i].pos = u64::MAX;
        }
        Self::new(sites, pops, contigs)
    }

    /// Genotypen in der Reihenfolge der Tabelle (0, 1, 2 Alt-Allele, `.` unbekannt), unabhängig
    /// davon, wie die BAM ihre Contigs ordnet: So lassen sich Proben vergleichen.
    pub fn genotype_string(&self, min_depth: u32) -> String {
        let mut out = vec![b'.'; self.sites.len()];
        let lost = self.lost();
        for (i, c) in self.counts.iter().enumerate() {
            if lost[i] {
                continue;
            }
            out[self.order[i]] = match c.genotype(min_depth) {
                Genotype::HomRef => b'0',
                Genotype::Het => b'1',
                Genotype::HomAlt => b'2',
                Genotype::Unknown => b'.',
            };
        }
        String::from_utf8(out).expect("ASCII")
    }

    /// Stellen, an denen Reads eines Allels fehlen können, weil sie auch anderswo passen. Dort sieht
    /// eine gemischte Stelle reinerbig aus, obwohl die gezählten Basen eindeutig sind.
    ///
    /// Einzelne Stellen: mehr als 15 % der Reads haben eine zu kleine MAPQ. Dazu alle Orte mit
    /// ALT- oder Patch-Sequenz, wenn die Datei ohne Rücksicht auf diese ausgerichtet ist: Reads des
    /// einen Allels liegen dann auf der Zusatzsequenz, oft mit hoher MAPQ. Zu erkennen ist das
    /// daran, dass an einem Fünftel dieser Orte die meisten Reads eine zu kleine MAPQ haben (gemessen
    /// 69 von 109 Orten, in zwölf richtig ausgerichteten Dateien höchstens einer). In einer solchen
    /// Datei von HG002 (BGISEQ, 100x) waren 10 von 2.899 Genotypen falsch.
    /// `QC_WGS_LOST_READS=0`: nicht prüfen.
    pub fn lost(&self) -> Vec<bool> {
        if std::env::var("QC_WGS_LOST_READS").is_ok_and(|v| v == "0") {
            return vec![false; self.sites.len()];
        }
        let share = |i: usize| self.low[i] as f64 / (self.low[i] + self.counts[i].depth() + self.counts[i].other).max(1) as f64;
        let in_alt = panel_alt();
        let alt: Vec<usize> = if in_alt.len() == self.sites.len() {
            (0..self.sites.len()).filter(|&i| in_alt[self.order[i]]).collect()
        } else {
            Vec::new()
        };
        let covered = alt.iter().filter(|&&i| self.low[i] + self.counts[i].depth() >= 5).count();
        let elsewhere = alt.iter().filter(|&&i| self.low[i] + self.counts[i].depth() >= 5 && share(i) > 0.5).count();
        let mut lost: Vec<bool> = (0..self.sites.len()).map(|i| share(i) > 0.15).collect();
        if covered >= 10 && 5 * elsewhere >= covered {
            alt.iter().for_each(|&i| lost[i] = true);
        }
        lost
    }

    /// Ordnet die Stellen den Contigs der BAM zu (Namen mit oder ohne `chr`). Stellen auf
    /// Contigs, die die BAM nicht hat, bleiben ungezählt.
    pub fn new(sites: Vec<Site>, populations: Vec<String>, contigs: &[String]) -> Self {
        let mut sites: Vec<(usize, Site)> = sites.into_iter().enumerate().collect();
        let tid_of = |name: &str| contigs.iter().position(|c| same_contig(c, name));
        // Der Name je Contig wird nur einmal gesucht, sonst dauert es bei 3.366 Contigs spürbar.
        let mut tids: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
        for (_, s) in &sites {
            if !tids.contains_key(&s.contig) {
                tids.insert(s.contig.clone(), tid_of(&s.contig).unwrap_or(usize::MAX));
            }
        }
        sites.sort_by_key(|(_, s)| (tids[&s.contig], s.pos));
        let (order, sites): (Vec<usize>, Vec<Site>) = sites.into_iter().unzip();
        let tid_of = |name: &str| tids.get(name).copied().filter(|&t| t != usize::MAX);
        let mut by_tid = vec![(0usize, 0usize); contigs.len()];
        let mut i = 0;
        while i < sites.len() {
            let Some(t) = tid_of(&sites[i].contig) else {
                break;
            };
            let start = i;
            while i < sites.len() && tid_of(&sites[i].contig) == Some(t) {
                i += 1;
            }
            by_tid[t] = (start, i);
        }
        let cursor = by_tid.iter().map(|r| r.0).collect();
        Fingerprint {
            counts: vec![Counts::default(); sites.len()],
            low: vec![0; sites.len()],
            sites,
            order,
            populations,
            by_tid,
            cursor,
            waiting: Default::default(),
            tidy_at: TIDY,
            per_fragment: !std::env::var("QC_WGS_FRAGMENT_BASES").is_ok_and(|v| v == "0"),
        }
    }

    /// Legt die Zählung eines anderen Stücks derselben Datei dazu (gleiche Stellen).
    pub fn merge(&mut self, o: &Fingerprint) {
        for (a, b) in self.counts.iter_mut().zip(&o.counts) {
            a.reference += b.reference;
            a.alt += b.alt;
            a.other += b.other;
        }
        self.low.iter_mut().zip(&o.low).for_each(|(a, b)| *a += b);
    }

    /// Zählt einen rohen Datensatz (ohne Längenfeld). Die Sätze müssen nach Ort sortiert kommen.
    ///
    /// Überlappen sich die beiden Reads eines Paars an einer Stelle, ist das dasselbe Molekül
    /// und zählt einmal; widersprechen sie sich, ist eine der beiden Basen ein Lesefehler, und
    /// keine zählt (`QC_WGS_FRAGMENT_BASES=0`: jeder Read zählt für sich, wie bis 0.2.0).
    pub fn push(&mut self, rec: &[u8]) {
        if rec.len() < 32 {
            return;
        }
        let tid = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        if tid < 0
            || pos < 0
            || flag & (UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE | SUPPLEMENTARY) != 0
        {
            return;
        }
        let low = rec[9] < MIN_MAPQ;
        let t = tid as usize;
        let Some(&(_, end)) = self.by_tid.get(t) else {
            return;
        };
        let pos = pos as u64;
        let mut k = self.cursor[t];
        while k < end && self.sites[k].pos < pos {
            k += 1;
        }
        self.cursor[t] = k;
        if k == end {
            return;
        }
        let l_name = rec[8] as usize;
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
        let cigar_at = 32 + l_name;
        let seq_at = cigar_at + 4 * n_cigar;
        let qual_at = seq_at + l_seq.div_ceil(2);
        if qual_at + l_seq > rec.len() {
            return;
        }
        let mate_tid = i32::from_le_bytes([rec[20], rec[21], rec[22], rec[23]]);
        let mate_pos = i32::from_le_bytes([rec[24], rec[25], rec[26], rec[27]]) as i64;
        let paired = self.per_fragment && flag & PAIRED != 0 && flag & MATE_UNMAPPED == 0 && mate_tid == tid && l_name > 0;
        // Der Partner kann dieselbe Stelle nur abdecken, wenn er nicht dahinter beginnt.
        let mut name = None;
        if self.waiting.len() > self.tidy_at {
            let from = k;
            self.waiting.retain(|(_, site), _| *site >= from);
            self.tidy_at = (2 * self.waiting.len()).max(TIDY);
        }
        let (mut ref_at, mut query_at) = (pos, 0usize);
        for c in 0..n_cigar {
            let o = cigar_at + 4 * c;
            let op = u32::from_le_bytes([rec[o], rec[o + 1], rec[o + 2], rec[o + 3]]);
            let len = (op >> 4) as u64;
            match op & 0xf {
                0 | 7 | 8 => {
                    let block_end = ref_at + len;
                    while k < end && self.sites[k].pos < block_end {
                        let s = &self.sites[k];
                        if low {
                            self.low[k] += (s.pos >= ref_at) as u32;
                        } else if s.pos >= ref_at {
                            let q = query_at + (s.pos - ref_at) as usize;
                            if rec[qual_at + q] >= MIN_BASEQ {
                                let byte = rec[seq_at + q / 2];
                                let code = if q.is_multiple_of(2) {
                                    byte >> 4
                                } else {
                                    byte & 0xf
                                };
                                let base = BASES[code as usize];
                                let base = if base == s.reference {
                                    Base::Reference
                                } else if base == s.alt {
                                    Base::Alt
                                } else {
                                    Base::Other
                                };
                                let n = &mut self.counts[k];
                                let first = if paired && mate_pos <= s.pos as i64 {
                                    let name = *name.get_or_insert_with(|| crate::repeats::name_hash(&rec[32..31 + l_name]));
                                    match self.waiting.remove(&(name, k)) {
                                        None if mate_pos >= pos as i64 => {
                                            self.waiting.insert((name, k), base);
                                            None
                                        }
                                        first => first,
                                    }
                                } else {
                                    None
                                };
                                match first {
                                    None => *n.of(base) += 1,
                                    Some(first) if first == base => {}
                                    Some(first) => *n.of(first) -= 1,
                                }
                            }
                        }
                        k += 1;
                    }
                    ref_at = block_end;
                    query_at += len as usize;
                }
                1 | 4 => query_at += len as usize,
                2 | 3 => {
                    // Stellen in einer Lücke des Reads zählen nicht.
                    let gap_end = ref_at + len;
                    while k < end && self.sites[k].pos < gap_end {
                        k += 1;
                    }
                    ref_at = gap_end;
                }
                _ => {}
            }
        }
    }
}

/// Genotyp einer Stelle. Bestimmt wird er nur, wenn die Zählung unter ihm mindestens
/// [`CLEAR`]-mal wahrscheinlicher ist als unter jedem anderen; sonst, unter `min_depth` oder bei
/// einem dritten Allel bleibt er unbekannt.
///
/// Bis 0.2.0 galten feste Anteile (unter 0,15 Ref, 0,2 bis 0,8 gemischt, über 0,85 Alt;
/// `QC_WGS_GENOTYPE=0`). Damit wurden aus 3 von 26 Basen sicher Ref/Ref, obwohl die Person
/// gemischt ist, und ein drittes Allel blieb unbemerkt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Genotype {
    HomRef,
    Het,
    HomAlt,
    Unknown,
}

/// So viele Basen zeigen an einer reinerbigen Stelle das andere Allel (Lesefehler, wenig fremde DNA).
const ODD: f64 = 0.01;
/// So viel wahrscheinlicher als jeder andere muss ein Genotyp sein.
const CLEAR: f64 = 100.0;

fn shares_only() -> bool {
    static OLD: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *OLD.get_or_init(|| std::env::var("QC_WGS_GENOTYPE").is_ok_and(|v| v == "0"))
}

impl Counts {
    fn of(&mut self, base: Base) -> &mut u32 {
        match base {
            Base::Reference => &mut self.reference,
            Base::Alt => &mut self.alt,
            Base::Other => &mut self.other,
        }
    }

    pub fn depth(&self) -> u32 {
        self.reference + self.alt
    }

    /// Trägt die Person hier ein Allel, das die Tabelle nicht kennt? Bei HG002 sind das 12 von
    /// 12.358 Stellen; ihre Basen sind keine Lesefehler.
    pub fn third_allele(&self) -> bool {
        self.other > 2 && 10 * self.other > self.depth() + self.other
    }

    /// Log-Wahrscheinlichkeit der Zählung bei Ref/Ref, gemischt und Alt/Alt.
    fn fits(&self) -> [f64; 3] {
        let (r, a) = (self.reference as f64, self.alt as f64);
        let (right, wrong) = ((1.0 - ODD).ln(), ODD.ln());
        [r * right + a * wrong, (r + a) * 0.5f64.ln(), r * wrong + a * right]
    }

    pub fn genotype(&self, min_depth: u32) -> Genotype {
        let d = self.depth();
        if d < min_depth {
            return Genotype::Unknown;
        }
        if !shares_only() {
            if self.third_allele() {
                return Genotype::Unknown;
            }
            let fits = self.fits();
            let of = [Genotype::HomRef, Genotype::Het, Genotype::HomAlt];
            let clear = |i: usize| (0..3).all(|j| i == j || fits[i] - fits[j] >= CLEAR.ln());
            return (0..3).find(|&i| clear(i)).map_or(Genotype::Unknown, |i| of[i]);
        }
        let ab = self.alt as f64 / d as f64;
        if ab < 0.15 {
            Genotype::HomRef
        } else if (0.2..=0.8).contains(&ab) {
            Genotype::Het
        } else if ab > 0.85 {
            Genotype::HomAlt
        } else {
            Genotype::Unknown
        }
    }
}

/// Ergebnis der Schätzung fremder DNA.
#[derive(Debug, Clone, PartialEq)]
pub struct Contamination {
    /// Geschätzter Anteil fremder DNA (0 bis 0,5).
    pub alpha: f64,
    /// Log-Likelihood beim Schätzwert und bei 0 (für den Abstand).
    pub log_lik: f64,
    pub log_lik_zero: f64,
    /// Benutzte Stellen.
    pub sites: usize,
    /// Bereich, in dem der Anteil mit 95 % Sicherheit liegt, soweit das Modell stimmt.
    pub range: (f64, f64),
}

/// Die Anteile um den besten herum, deren Log-Likelihood höchstens 1,92 kleiner ist
/// (Likelihood-Quotient, 95 %).
fn range(alpha: f64, best: f64, log_lik: impl Fn(f64) -> f64) -> (f64, f64) {
    let edge = |end: f64| {
        if best - log_lik(end) < 1.92 {
            return end;
        }
        let (mut inside, mut outside) = (alpha, end);
        for _ in 0..20 {
            let mid = (inside + outside) / 2.0;
            if best - log_lik(mid) < 1.92 { inside = mid } else { outside = mid }
        }
        inside
    };
    (edge(0.0), edge(0.5))
}

/// Schätzt den Anteil fremder DNA wie VerifyBamID ohne Chip-Genotypen (FREEMIX): Die Probe
/// hat an jeder Stelle einen unbekannten Genotyp nach Hardy-Weinberg mit der Allelfrequenz
/// `af`; ein Anteil `alpha` der Basen stammt von einer fremden Person mit eigenem Genotyp aus
/// derselben Verteilung; jede Base ist mit `err` falsch gelesen. Maximiert wird die
/// Likelihood der Ref- und Alt-Zählungen über `alpha` in [0, 0,5] (Goldener Schnitt).
/// `af(i)` liefert die Frequenz für Stelle i (z. B. gesamt oder an die Herkunft angepasst);
/// Stellen mit `use_site(i) == false` oder ohne Tiefe fehlen.
pub fn contamination(
    counts: &[Counts],
    af: impl Fn(usize) -> f64,
    use_site: impl Fn(usize) -> bool,
    err: f64,
    max_depth: u32,
) -> Contamination {
    contamination_by(UNRELATED, counts, af, use_site, err, max_depth)
}

/// Verwandtschaft als Anteile des Genoms, auf denen zwei Menschen kein, ein oder beide Allele
/// vom selben Vorfahren haben.
pub type Kin = [f64; 3];
pub const UNRELATED: Kin = [1.0, 0.0, 0.0];
pub const PARENT_CHILD: Kin = [0.0, 1.0, 0.0];
pub const SIBLINGS: Kin = [0.25, 0.5, 0.25];

/// Wahrscheinlichkeit der Genotypen beider Menschen (Zahl der Alt-Allele) bei Allelfrequenz `p`.
fn together(p: f64, kin: Kin) -> [[f64; 3]; 3] {
    let q = 1.0 - p;
    let one = [q * q, 2.0 * p * q, p * p];
    let shared = [[q * q * q, q * q * p, 0.0], [q * q * p, p * q, p * p * q], [0.0, p * p * q, p * p * p]];
    std::array::from_fn(|g| std::array::from_fn(|h| {
        kin[0] * one[g] * one[h] + kin[1] * shared[g][h] + if g == h { kin[2] * one[g] } else { 0.0 }
    }))
}

/// Wie [`contamination`], wenn die fremde DNA von einem Menschen dieser Verwandtschaft stammt.
/// Geteilte Allele sind nicht als fremd zu sehen; ohne dieses Wissen kommt der Anteil eines
/// Elternteils deshalb viel zu niedrig heraus (HG002 mit 20 % eines Elternteils: etwa 15 %).
pub fn contamination_by(
    kin: Kin,
    counts: &[Counts],
    af: impl Fn(usize) -> f64,
    use_site: impl Fn(usize) -> bool,
    err: f64,
    max_depth: u32,
) -> Contamination {
    let picked: Vec<(u32, u32, [[f64; 3]; 3])> = counts
        .iter()
        .enumerate()
        .filter(|(i, c)| use_site(*i) && c.depth() > 0 && c.depth() <= max_depth)
        .map(|(i, c)| (c.reference, c.alt, together(af(i).clamp(1e-4, 1.0 - 1e-4), kin)))
        .collect();
    let log_lik = |alpha: f64| -> f64 {
        let mut total = 0.0;
        for &(r, a, ref prior) in &picked {
            let mut site = 0.0;
            for (g, row) in prior.iter().enumerate() {
                for (h, both) in row.iter().enumerate() {
                    let frac = (1.0 - alpha) * g as f64 / 2.0 + alpha * h as f64 / 2.0;
                    let pa = frac * (1.0 - err) + (1.0 - frac) * err;
                    site += both * pa.powi(a as i32) * (1.0 - pa).powi(r as i32);
                }
            }
            total += site.max(1e-300).ln();
        }
        total
    };
    // Bei wenig Reads kann die Likelihood mehrere Gipfel haben: erst ein Raster, dann der
    // Goldene Schnitt um den höchsten Punkt.
    const GRID: [f64; 12] = [0.0, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.07, 0.12, 0.2, 0.3, 0.4, 0.5];
    let at = GRID.map(&log_lik);
    let top = (0..GRID.len()).fold(0, |a, b| if at[b] > at[a] { b } else { a });
    let (mut lo, mut hi) = (GRID[top.saturating_sub(1)], GRID[(top + 1).min(GRID.len() - 1)]);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (log_lik(x1), log_lik(x2));
    for _ in 0..60 {
        if f1 >= f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = log_lik(x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = log_lik(x2);
        }
    }
    let alpha = (lo + hi) / 2.0;
    let zero = log_lik(0.0);
    let (alpha, best) = if zero >= log_lik(alpha) {
        (0.0, zero)
    } else {
        (alpha, log_lik(alpha))
    };
    Contamination {
        alpha,
        log_lik: best,
        log_lik_zero: zero,
        sites: picked.len(),
        range: range(alpha, best, log_lik),
    }
}

/// Fremde DNA von einer Person anderer Herkunft, siehe [`foreign_mixture`].
#[derive(Debug, Clone)]
pub struct Mixture {
    pub alpha: f64,
    /// Herkunft der Probe und der fremden Person, je Population der Tabelle.
    pub own: Vec<f64>,
    pub foreign: Vec<f64>,
    pub log_lik: f64,
    /// wie in [`Contamination`], bei festen Herkünften
    pub range: (f64, f64),
}

/// Wie [`contamination`], aber mit eigener Herkunft für beide Personen. Mit nur einer Herkunft
/// kommt der Anteil zu hoch heraus, wenn die fremde DNA von einer Person anderer Herkunft stammt:
/// Bei HG00096 (EUR) mit 5 % NA18525 (EAS) wurden es im Mittel 5,8 %, weil Allele, die in Europa
/// selten sind, unter dem Modell nur mit einem größeren Anteil zu erklären sind. Abwechselnd
/// werden die Herkünfte (EM über die Genotypen beider Personen) und der Anteil (Goldener Schnitt)
/// verbessert, bis sich die Likelihood nicht mehr ändert. `start` ist das Ergebnis mit einer
/// Herkunft `weights`; ohne fremde DNA darin gibt es nichts zu verbessern (`None`).
pub fn foreign_mixture(
    fp: &Fingerprint,
    use_site: impl Fn(usize) -> bool,
    err: f64,
    max_depth: u32,
    weights: &[f64],
    start: &Contamination,
) -> Option<Mixture> {
    let k = weights.len();
    if k == 0 || start.alpha <= 0.0 {
        return None;
    }
    let sites: Vec<(f64, f64, &[f64])> = fp
        .counts
        .iter()
        .enumerate()
        .filter(|(i, c)| use_site(*i) && c.depth() > 0 && c.depth() <= max_depth && fp.sites[*i].pop_af.len() == k)
        .map(|(i, c)| (c.reference as f64, c.alt as f64, &fp.sites[i].pop_af[..]))
        .collect();
    let freq = |w: &[f64], f: &[f64]| w.iter().zip(f).map(|(w, f)| w * f).sum::<f64>().clamp(1e-4, 1.0 - 1e-4);
    let prior = |p: f64| [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p];
    // Logarithmen der Wahrscheinlichkeit einer Alt- und einer Ref-Base je Genotyppaar
    let logs = |alpha: f64| {
        let mut t = [[(0.0, 0.0); 3]; 3];
        for (g, row) in t.iter_mut().enumerate() {
            for (h, x) in row.iter_mut().enumerate() {
                let frac = (1.0 - alpha) * g as f64 / 2.0 + alpha * h as f64 / 2.0;
                let pa = frac * (1.0 - err) + (1.0 - frac) * err;
                *x = (pa.ln(), (1.0 - pa).ln());
            }
        }
        t
    };
    let log_lik = |alpha: f64, p: &[([f64; 3], [f64; 3])]| -> f64 {
        let t = logs(alpha);
        let mut total = 0.0;
        for ((r, a, _), (own, foreign)) in sites.iter().zip(p) {
            let mut site = 0.0;
            for g in 0..3 {
                for h in 0..3 {
                    site += own[g] * foreign[h] * (a * t[g][h].0 + r * t[g][h].1).exp();
                }
            }
            total += site.max(1e-300).ln();
        }
        total
    };
    let priors = |own: &[f64], foreign: &[f64]| -> Vec<([f64; 3], [f64; 3])> {
        sites.iter().map(|(_, _, f)| (prior(freq(own, f)), prior(freq(foreign, f)))).collect()
    };
    // bester Anteil bei festen Herkünften, nahe einem Startwert
    let best_share = |alpha: f64, p: &[([f64; 3], [f64; 3])]| -> (f64, f64) {
        let (mut lo, mut hi) = (alpha / 2.0, (1.5 * alpha).min(0.5));
        let g = (5f64.sqrt() - 1.0) / 2.0;
        let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
        let (mut f1, mut f2) = (log_lik(x1, p), log_lik(x2, p));
        for _ in 0..16 {
            if f1 >= f2 {
                (hi, x2, f2) = (x2, x1, f1);
                x1 = hi - g * (hi - lo);
                f1 = log_lik(x1, p);
            } else {
                (lo, x1, f1) = (x1, x2, f2);
                x2 = lo + g * (hi - lo);
                f2 = log_lik(x2, p);
            }
        }
        if f1 >= f2 { (x1, f1) } else { (x2, f2) }
    };
    // Bei kleinem Anteil findet das EM die fremde Herkunft nur sehr langsam. Deshalb beginnt es
    // bei der besten einzelnen Population oder, wenn keine besser passt, bei der eigenen Herkunft.
    let mut own = weights.to_vec();
    let mut foreign = own.clone();
    let (mut alpha, mut best) = best_share(start.alpha, &priors(&own, &foreign));
    for one in 0..k {
        let w: Vec<f64> = (0..k).map(|j| if j == one { 0.96 } else { 0.04 / (k - 1).max(1) as f64 }).collect();
        let (a, l) = best_share(start.alpha, &priors(&own, &w));
        if l > best {
            (alpha, best, foreign) = (a, l, w);
        }
    }
    for _ in 0..20 {
        let t = logs(alpha);
        for _ in 0..5 {
            let (mut next_own, mut next_foreign) = (vec![0.0; k], vec![0.0; k]);
            for (r, a, f) in &sites {
                let (p, q) = (freq(&own, f), freq(&foreign, f));
                let (pg, ph) = (prior(p), prior(q));
                let (mut sum, mut alt_own, mut alt_foreign) = (0.0, 0.0, 0.0);
                for g in 0..3 {
                    for h in 0..3 {
                        let x = pg[g] * ph[h] * (a * t[g][h].0 + r * t[g][h].1).exp();
                        sum += x;
                        alt_own += x * g as f64;
                        alt_foreign += x * h as f64;
                    }
                }
                if sum <= 0.0 {
                    continue;
                }
                let (e, d) = (alt_own / sum, alt_foreign / sum);
                for j in 0..k {
                    next_own[j] += own[j] * (e * f[j] / p + (2.0 - e) * (1.0 - f[j]) / (1.0 - p));
                    next_foreign[j] += foreign[j] * (d * f[j] / q + (2.0 - d) * (1.0 - f[j]) / (1.0 - q));
                }
            }
            for (w, n) in [(&mut own, next_own), (&mut foreign, next_foreign)] {
                let sum: f64 = n.iter().sum();
                w.iter_mut().zip(n).for_each(|(w, n)| *w = n / sum);
            }
        }
        let (a, now) = best_share(alpha, &priors(&own, &foreign));
        alpha = a;
        if now - best < 0.05 {
            best = best.max(now);
            break;
        }
        best = now;
    }
    let last = priors(&own, &foreign);
    let range = range(alpha, log_lik(alpha, &last), |a| log_lik(a, &last));
    Some(Mixture { alpha, own, foreign, log_lik: best, range })
}

/// Anteile der Herkunft aus den Populationen der Tabelle, wie eine überwachte
/// ADMIXTURE-Schätzung mit festen Allelfrequenzen: Jede Allelkopie stammt mit Gewicht w_k aus
/// Population k; EM über die Gewichte. Ergebnis summiert zu 1.
///
/// Die Kopien je Stelle sind Erwartungswerte aus den Zählungen, nicht feste Genotypen: So trägt
/// auch ein einzelner Read bei. Aus festen Genotypen (bis 0.2.0) blieb unter 10x nichts übrig,
/// alle Gruppen galten als gleich wahrscheinlich, und der Anteil fremder DNA wurde bei 2x bis zu
/// 47 Prozentpunkte zu hoch.
pub fn ancestry(fp: &Fingerprint, rounds: usize) -> Vec<f64> {
    let k = fp.populations.len();
    if k == 0 {
        return Vec::new();
    }
    let called_only = std::env::var("QC_WGS_ANCESTRY").is_ok_and(|v| v == "0");
    let sites: Vec<([f64; 3], &[f64])> = fp
        .counts
        .iter()
        .enumerate()
        .filter(|(i, c)| is_autosome(&fp.sites[*i].contig) && c.depth() > 0 && !c.third_allele() && fp.sites[*i].pop_af.len() == k)
        .filter_map(|(i, c)| {
            let mut fits = c.fits();
            if called_only {
                let g = [Genotype::HomRef, Genotype::Het, Genotype::HomAlt].iter().position(|g| *g == c.genotype(10))?;
                fits = std::array::from_fn(|j| if j == g { 0.0 } else { f64::NEG_INFINITY });
            }
            let best = fits.iter().fold(f64::MIN, |a, b| a.max(*b));
            Some((fits.map(|x| (x - best).exp()), &fp.sites[i].pop_af[..]))
        })
        .collect();
    let mut w = vec![1.0 / k as f64; k];
    if sites.is_empty() {
        return w;
    }
    for _ in 0..rounds {
        let mut acc = vec![0.0; k];
        for (fits, f) in &sites {
            let p: f64 = w.iter().zip(*f).map(|(w, f)| w * f.clamp(1e-4, 1.0 - 1e-4)).sum();
            let g = [(1.0 - p) * (1.0 - p) * fits[0], 2.0 * p * (1.0 - p) * fits[1], p * p * fits[2]];
            let alt = (g[1] + 2.0 * g[2]) / (g[0] + g[1] + g[2]);
            for j in 0..k {
                let f = f[j].clamp(1e-4, 1.0 - 1e-4);
                acc[j] += w[j] * (alt * f / p + (2.0 - alt) * (1.0 - f) / (1.0 - p));
            }
        }
        let total: f64 = acc.iter().sum();
        for j in 0..k {
            w[j] = acc[j] / total;
        }
    }
    w
}

/// Which entries of the built-in table (and of `genotype_string`) lie on an autosome.
pub fn panel_autosomal() -> Vec<bool> {
    Fingerprint::parse(PANEL).expect("mitgelieferte Tabelle ist gültig").0.iter().map(|s| is_autosome(&s.contig)).collect()
}

/// Which entries of the built-in table lie where GRCh38 has an ALT or patch sequence as well.
fn panel_alt() -> &'static [bool] {
    static ALT: std::sync::OnceLock<Vec<bool>> = std::sync::OnceLock::new();
    ALT.get_or_init(|| {
        let regions: Vec<(&str, u64, u64)> = ALT_REGIONS
            .lines()
            .filter(|l| !l.starts_with('#'))
            .filter_map(|l| {
                let mut c = l.split('\t');
                Some((c.next()?, c.next()?.parse().ok()?, c.next()?.parse().ok()?))
            })
            .collect();
        let sites = Fingerprint::parse(PANEL).expect("mitgelieferte Tabelle ist gültig").0;
        sites.iter().map(|s| regions.iter().any(|r| r.0 == s.contig && (r.1..=r.2).contains(&(s.pos + 1)))).collect()
    })
}

/// Chromosom 1 bis 22 (mit oder ohne `chr`).
pub fn is_autosome(name: &str) -> bool {
    let n = name.strip_prefix("chr").unwrap_or(name);
    matches!(n.parse::<u32>(), Ok(1..=22)) && !n.starts_with('0')
}

/// X ohne die pseudoautosomalen Bereiche (die Tabelle enthält nur solche Stellen).
pub fn is_x(name: &str) -> bool {
    name.strip_prefix("chr").unwrap_or(name) == "X"
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Baut einen rohen BAM-Satz mit einem einzigen Stück `M`.
    fn record(
        tid: i32,
        pos: i32,
        flag: u16,
        mapq: u8,
        cigar: &[(u32, u32)],
        seq: &[u8],
    ) -> Vec<u8> {
        let name = b"r\0";
        let mut r = Vec::new();
        r.extend(tid.to_le_bytes());
        r.extend(pos.to_le_bytes());
        r.push(name.len() as u8);
        r.push(mapq);
        r.extend(0u16.to_le_bytes());
        r.extend((cigar.len() as u16).to_le_bytes());
        r.extend(flag.to_le_bytes());
        r.extend((seq.len() as u32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend(0i32.to_le_bytes());
        r.extend(name);
        for (len, op) in cigar {
            r.extend((len << 4 | op).to_le_bytes());
        }
        let code = |b: u8| BASES.iter().position(|&x| x == b).unwrap() as u8;
        for pair in seq.chunks(2) {
            let hi = code(pair[0]) << 4;
            let lo = pair.get(1).map_or(0, |&b| code(b));
            r.push(hi | lo);
        }
        r.extend(std::iter::repeat_n(30u8, seq.len()));
        r
    }

    fn fp() -> Fingerprint {
        let text = "#contig\tpos\tref\talt\taf\tafr\tnfe\nchr1\t3\tA\tG\t0.5\t0.4\t0.6\nchr1\t6\tC\tT\t0.5\t0.5\t0.5\n";
        let (sites, pops) = Fingerprint::parse(text).unwrap();
        assert_eq!(pops, vec!["afr", "nfe"]);
        Fingerprint::new(sites, pops, &["1".to_string()])
    }

    /// Ein Read eines Paars mit seinem Partner auf demselben Contig.
    fn mate(name: u8, pos: i32, mate_pos: i32, qual: u8, seq: &[u8]) -> Vec<u8> {
        let mut r = record(0, pos, 0x1, 60, &[(seq.len() as u32, 0)], seq);
        r[20..24].copy_from_slice(&0i32.to_le_bytes());
        r[24..28].copy_from_slice(&mate_pos.to_le_bytes());
        r[32] = name;
        let n = r.len();
        r[n - seq.len()..].fill(qual);
        r
    }

    #[test]
    fn a_fragment_counts_once_per_site() {
        let count = |reads: &[Vec<u8>]| {
            let mut f = fp();
            reads.iter().for_each(|r| f.push(r));
            let c = f.counts[1];
            (c.reference, c.alt, c.other)
        };
        // Stelle 5 (C/T): beide Reads sehen T
        assert_eq!(count(&[mate(b'a', 0, 2, 30, b"AAAAATAA"), mate(b'a', 2, 0, 30, b"AAATAA")]), (0, 1, 0));
        // gleicher Beginn
        assert_eq!(count(&[mate(b'a', 2, 2, 30, b"AAATAA"), mate(b'a', 2, 2, 30, b"AAATAA")]), (0, 1, 0));
        // sie widersprechen sich: keine zählt
        assert_eq!(count(&[mate(b'a', 0, 2, 30, b"AAAAATAA"), mate(b'a', 2, 0, 30, b"AAACAA")]), (0, 0, 0));
        // schlechte Qualität im ersten: der zweite zählt
        assert_eq!(count(&[mate(b'a', 0, 2, 5, b"AAAAATAA"), mate(b'a', 2, 0, 30, b"AAACAA")]), (1, 0, 0));
        // der zweite beginnt hinter der Stelle
        assert_eq!(count(&[mate(b'a', 0, 7, 30, b"AAAAATAA"), mate(b'a', 7, 0, 30, b"AAACAA")]), (0, 1, 0));
        // zwei Fragmente
        assert_eq!(count(&[mate(b'a', 0, 2, 30, b"AAAAATAA"), mate(b'b', 0, 2, 30, b"AAAAACAA"), mate(b'b', 2, 0, 30, b"AAACAA"), mate(b'a', 2, 0, 30, b"AAATAA")]), (1, 1, 0));
    }

    /// Reads mit zu kleiner MAPQ zählen nicht, machen die Stelle aber offen; fehlen sie an vielen
    /// Orten mit ALT-Sequenz, bleiben alle diese Orte offen, auch die mit lauter guten Reads.
    #[test]
    fn sites_with_lost_reads_stay_open() {
        let mut f = fp();
        (0..20).for_each(|_| f.push(&record(0, 0, 0, 60, &[(8, 0)], b"AAAAACAA")));
        assert_eq!(f.genotype_string(10), "00");
        // drei Reads anderswo gesehen: 3 von 23 sind noch zu wenige, bei vier ist die Stelle offen
        (0..3).for_each(|_| f.push(&record(0, 4, 0, 0, &[(4, 0)], b"ATAA")));
        assert_eq!((f.genotype_string(10).as_str(), f.low[0], f.low[1]), ("00", 0, 3));
        f.push(&record(0, 4, 0, 0, &[(4, 0)], b"ATAA"));
        assert_eq!((f.genotype_string(10).as_str(), f.counts[1].alt), ("0.", 0));

        let names: Vec<String> = (1..=22).map(|c| format!("chr{c}")).collect();
        let mut f = Fingerprint::builtin_for(&names, Build::Grch38);
        f.counts.iter_mut().for_each(|c| c.reference = 30);
        assert!(f.lost().iter().all(|l| !l));
        let alt: Vec<usize> = (0..f.sites.len()).filter(|&i| panel_alt()[f.order[i]]).collect();
        assert_eq!(alt.len(), 457);
        let some = alt.len() / 5 + 1;
        alt.iter().take(some).for_each(|&i| f.low[i] = 40);
        let lost = f.lost();
        assert!(alt.iter().all(|&i| lost[i]));
        assert_eq!(lost.iter().filter(|l| **l).count(), 457);
    }

    /// 20 % fremde DNA, 30 Reads je Stelle: Beim Elternteil gewinnt das Modell für Verwandte und
    /// trifft den Anteil, bei einem Fremden das andere.
    #[test]
    fn foreign_dna_of_a_parent() {
        let mut x = 88172645463325252u64;
        let mut coin = |p: f64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            ((x >> 11) as f64 / (1u64 << 53) as f64) < p
        };
        for parent in [true, false] {
            let counts: Vec<Counts> = (0..6000).map(|_| {
                let own = [coin(0.4), coin(0.4)];
                let other = [if parent { own[0] } else { coin(0.4) }, coin(0.4)];
                let share = |g: [bool; 2]| (g[0] as u8 + g[1] as u8) as f64 / 2.0;
                let frac = 0.8 * share(own) + 0.2 * share(other);
                let alt = (0..30).filter(|_| coin(frac)).count() as u32;
                Counts { reference: 30 - alt, alt, other: 0 }
            }).collect();
            let by = |kin| contamination_by(kin, &counts, |_| 0.4, |_| true, 1e-4, 100);
            let (stranger, family) = (by(UNRELATED), by(PARENT_CHILD));
            assert_eq!(family.log_lik > stranger.log_lik + 10.0, parent);
            let found = if parent { family.alpha } else { stranger.alpha };
            assert!((found - 0.2).abs() < 0.01, "{parent} {found}");
            assert!(!parent || stranger.alpha < 0.16, "{stranger:?}");
        }
    }

    /// Zwei Reads je Stelle, keine fremde DNA, eine Person der zweiten Gruppe: Die Gruppe wird
    /// auch ohne einen einzigen festen Genotyp gefunden, und der Bereich enthält 0.
    #[test]
    fn ancestry_and_range_with_two_reads_per_site() {
        let mut x = 88172645463325252u64;
        let mut coin = |p: f64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            ((x >> 11) as f64 / (1u64 << 53) as f64) < p
        };
        let (mut sites, mut counts) = (Vec::new(), Vec::new());
        for i in 0..6000u64 {
            let f = if i % 2 == 0 { [0.2, 0.7] } else { [0.7, 0.2] };
            sites.push(Site { contig: "chr1".into(), pos: 10 * i, reference: b'A', alt: b'G', af: 0.45, pop_af: f.to_vec() });
            let share = (coin(f[1]) as u8 + coin(f[1]) as u8) as f64 / 2.0;
            let alt = coin(share) as u32 + coin(share) as u32;
            counts.push(Counts { reference: 2 - alt, alt, other: 0 });
        }
        let mut f = Fingerprint::new(sites, vec!["a".into(), "b".into()], &["chr1".to_string()]);
        f.counts = counts;
        assert!(f.counts.iter().all(|c| c.genotype(10) == Genotype::Unknown));
        let w = ancestry(&f, 200);
        assert!(w[1] > 0.9, "{w:?}");
        let af = |i: usize| f.sites[i].pop_af.iter().zip(&w).map(|(p, w)| p * w).sum();
        let c = contamination(&f.counts, af, |_| true, 1e-4, 20);
        assert!(c.range.0 <= 0.001 && c.alpha <= c.range.1 && c.range.1 < 0.1, "{c:?}");
    }

    /// Zählungen von HG002 bis HG004 mit dem Genotyp aus dem GIAB-Vergleichssatz: Mit festen
    /// Anteilen wurden die ersten beiden sicher und falsch reinerbig.
    #[test]
    fn genotype_only_where_the_reads_are_clear() {
        let g = |reference, alt, other| Counts { reference, alt, other }.genotype(10);
        assert_eq!(g(23, 3, 0), Genotype::Unknown);
        assert_eq!(g(16, 2, 0), Genotype::Unknown);
        assert_eq!(g(28, 1, 0), Genotype::HomRef);
        assert_eq!(g(0, 10, 0), Genotype::HomAlt);
        assert_eq!(g(17, 11, 0), Genotype::Het);
        assert_eq!(g(9, 0, 0), Genotype::Unknown);
        // drittes Allel: 0/18/16 ist nicht Alt/Alt
        assert_eq!(g(0, 18, 16), Genotype::Unknown);
        assert_eq!(g(0, 30, 2), Genotype::HomAlt);
    }

    #[test]
    fn unreliable_sites_stay_without_genotype() {
        let (sites, _) = Fingerprint::parse(PANEL).unwrap();
        for (contig, pos) in UNRELIABLE {
            assert!(sites.iter().any(|s| s.contig == contig && s.pos + 1 == pos), "{contig}:{pos}");
        }
        let f = Fingerprint::builtin(&["chr5".to_string()]);
        assert!(f.sites.iter().all(|s| s.pos + 1 != 4_003_255 || s.contig != "chr5"));
        assert_eq!(f.sites.len(), sites.len());
    }

    #[test]
    fn counts_ref_alt_and_skips_deletions() {
        let mut f = fp();
        // Read ab 0: Stelle 2 (ab 0) ist G = alt, Stelle 5 ist C = ref.
        f.push(&record(0, 0, 0, 60, &[(8, 0)], b"AAGAACAA"));
        // Read mit Deletion über Stelle 5: 3M 3D 2M ab 0, Stelle 2 = A = ref.
        f.push(&record(0, 0, 0, 60, &[(3, 0), (3, 2), (2, 0)], b"AAAAA"));
        // MAPQ zu klein und Duplikat zählen nicht.
        f.push(&record(0, 1, 0, 5, &[(6, 0)], b"AGAACA"));
        f.push(&record(0, 1, 0x400, 60, &[(6, 0)], b"AGAACA"));
        assert_eq!(
            f.counts[0],
            Counts {
                reference: 1,
                alt: 1,
                other: 0
            }
        );
        assert_eq!(
            f.counts[1],
            Counts {
                reference: 1,
                alt: 0,
                other: 0
            }
        );
    }

    /// Mischung bekannter Anteile: zwei Personen mit Genotypen nach Hardy-Weinberg, Basen
    /// gezogen mit Anteil alpha von der zweiten. Die Schätzung trifft alpha auf 0,5 %-Punkte.
    #[test]
    fn contamination_recovers_known_mixture() {
        let mut x = 99u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        for alpha in [0.0, 0.01, 0.03, 0.1] {
            let mut counts = Vec::new();
            let mut afs = Vec::new();
            for _ in 0..8000 {
                let p = 0.25 + 0.5 * rnd();
                let geno = |r: f64| {
                    (r < p * p) as u32 * 2 + (r >= p * p && r < p * p + 2.0 * p * (1.0 - p)) as u32
                };
                let (a, b) = (geno(rnd()), geno(rnd()));
                let mut c = Counts::default();
                for _ in 0..30 {
                    let from_b = rnd() < alpha;
                    let g = if from_b { b } else { a };
                    let alt = rnd() < g as f64 / 2.0;
                    let alt = if rnd() < 0.002 { !alt } else { alt };
                    if alt { c.alt += 1 } else { c.reference += 1 }
                }
                counts.push(c);
                afs.push(p);
            }
            let est = contamination(&counts, |i| afs[i], |_| true, 0.002, 1000);
            assert!(
                (est.alpha - alpha).abs() < 0.005,
                "alpha {alpha}: {}",
                est.alpha
            );
        }
    }

    /// Fremde DNA aus einer anderen Population: Mit einer Herkunft kommt zu viel heraus, mit zweien
    /// der gezogene Anteil, und die Herkunft der fremden Person wird erkannt.
    #[test]
    fn foreign_dna_from_another_population() {
        let mut x = 5u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        for alpha in [0.0, 0.05] {
            let mut text = String::from("#contig\tpos\tref\talt\taf\ta\tb\n");
            let mut counts = Vec::new();
            for i in 0..8000 {
                let (p, q) = (0.02 + 0.96 * rnd(), 0.02 + 0.96 * rnd());
                text.push_str(&format!("chr1\t{}\tA\tG\t{}\t{p}\t{q}\n", i + 1, (p + q) / 2.0));
                let mut person = |p: f64| (rnd() < p) as u32 + (rnd() < p) as u32;
                let (own, foreign) = (person(p), person(q));
                let mut c = Counts::default();
                for _ in 0..30 {
                    let g = if rnd() < alpha { foreign } else { own };
                    let alt = (rnd() < g as f64 / 2.0) != (rnd() < 0.002);
                    if alt { c.alt += 1 } else { c.reference += 1 }
                }
                counts.push(c);
            }
            let (sites, pops) = Fingerprint::parse(&text).unwrap();
            let mut f = Fingerprint::new(sites, pops, &["1".to_string()]);
            f.counts = counts;
            let af: Vec<f64> = f.sites.iter().map(|s| s.pop_af[0]).collect();
            let one = contamination(&f.counts, |i| af[i], |_| true, 0.002, 1000);
            let two = foreign_mixture(&f, |_| true, 0.002, 1000, &[1.0, 0.0], &one);
            if alpha == 0.0 {
                assert!(two.map_or(0.0, |t| t.alpha) < 0.001);
                continue;
            }
            let two = two.unwrap();
            assert!(one.alpha > alpha + 0.005, "one ancestry: {}", one.alpha);
            assert!((two.alpha - alpha).abs() < 0.003, "two ancestries: {}", two.alpha);
            assert!(two.own[0] > 0.95 && two.foreign[1] > 0.9, "{two:?}");
        }
    }

    #[test]
    fn ancestry_finds_the_population() {
        let mut x = 7u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut sites = Vec::new();
        let mut counts = Vec::new();
        for i in 0..5000 {
            let (pa, pb) = (0.1 + 0.8 * rnd(), 0.1 + 0.8 * rnd());
            // Person aus Population b.
            let g = (rnd() < pb) as u32 + (rnd() < pb) as u32;
            sites.push(Site {
                contig: "chr1".into(),
                pos: i,
                reference: b'A',
                alt: b'G',
                af: 0.5,
                pop_af: vec![pa, pb],
            });
            counts.push(Counts {
                reference: 20 - 10 * g,
                alt: 10 * g,
                other: 0,
            });
        }
        let mut f = Fingerprint::new(sites, vec!["a".into(), "b".into()], &["chr1".to_string()]);
        f.counts = counts;
        let w = ancestry(&f, 100);
        assert!(w[1] > 0.95, "{w:?}");
    }

    #[test]
    fn insertion_shifts_query() {
        let mut f = fp();
        // 2M 2I 6M ab 0: Referenzstelle 2 ist Read-Base 4.
        f.push(&record(
            0,
            0,
            0,
            60,
            &[(2, 0), (2, 1), (6, 0)],
            b"AATTGAATAA",
        ));
        assert_eq!(f.counts[0].alt, 1);
        assert_eq!(f.counts[1].alt, 1);
    }
}
