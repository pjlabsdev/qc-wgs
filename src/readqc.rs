//! Lesequalität aus den Reads selbst, wie sie aus dem Sequenzierer kommen: die Teile von FastQC,
//! die für WGS zählen, und die Telomer-Zählung von TelSeq. Ein Durchgang je Read, ohne
//! Referenz, getrennt nach erstem und zweitem Read eines Paars.
//!
//! Gezählt wird:
//! - Basenqualität je Zyklus als Verteilung (daraus Median und Quartile wie FastQC
//!   „Per base sequence quality“),
//! - Basen A, C, G, T, N je Zyklus („Per base sequence content“, „Per base N content“),
//! - mittlere Qualität je Read („Per sequence quality scores“),
//! - GC-Anteil je Read in ganzen Prozent („Per sequence GC content“),
//! - erste Fundstelle der Adapter-Anfänge aus der FastQC-Liste je Read („Adapter Content“),
//! - Telomer-Wiederholungen TTAGGG und CCCTAA je Read (TelSeq).
//!
//! Teilstände aus mehreren Threads werden mit [`ReadQc::merge`] zusammengelegt; das Ergebnis
//! hängt nicht von der Aufteilung ab.

/// Größter Zyklus mit eigenem Fach; längere Reads zählen ab hier im letzten Fach.
pub const MAX_CYCLE: usize = 500;
/// Größte Phred-Qualität mit eigenem Fach.
pub const MAX_QUAL: usize = 93;
/// Länge der Adapter-Anfänge, wie FastQC (12 Basen).
pub const ADAPTER_LEN: usize = 12;
/// Adapter-Anfänge aus der Vorgabeliste von FastQC 0.12 (`adapter_list.txt`), dazu der
/// Anfang des MGI/DNBSEQ-Adapters.
pub const ADAPTERS: [(&str, &[u8; ADAPTER_LEN]); 7] = [
    ("Illumina Universal", b"AGATCGGAAGAG"),
    ("Illumina Small RNA 3'", b"TGGAATTCTCGG"),
    ("Illumina Small RNA 5'", b"GATCGTCGGACT"),
    ("Nextera", b"CTGTCTCTTATA"),
    ("MGI/DNBSEQ", b"AAGTCGGAGGCC"),
    ("PolyA", b"AAAAAAAAAAAA"),
    ("PolyG", b"GGGGGGGGGGGG"),
];
/// Größte Zahl an Telomer-Wiederholungen je Read mit eigenem Fach.
pub const MAX_TEL: usize = 64;
/// TelSeq-Vorgabe: Ein Read gilt ab so vielen Wiederholungen als telomerisch.
pub const TEL_K: usize = 7;
/// TelSeq: Basen des Genoms mit GC-Anteil 48 bis 52 % (Ding et al. 2014, Konstante im Code).
pub const TEL_GENOME_GC_BASES: f64 = 332_720_800.0;
/// TelSeq: Zahl der Chromosomenenden.
pub const TEL_ENDS: f64 = 46.0;

/// Zähler für einen der beiden Reads eines Paars (oder für Einzelreads).
#[derive(Debug, Clone)]
pub struct MateQc {
    pub reads: u64,
    pub bases: u64,
    /// Längste gesehene Read-Länge (begrenzt auf `MAX_CYCLE`).
    pub cycles: usize,
    /// `qual[c * (MAX_QUAL + 1) + q]`: Basen mit Qualität q im Zyklus c.
    pub qual: Vec<u64>,
    /// `base[c * 5 + b]`, b = A, C, G, T, N.
    pub base: Vec<u64>,
    /// Reads nach mittlerer Qualität, abgerundet wie FastQC.
    pub mean_qual: Vec<u64>,
    /// Je Read-Länge: Reads nach Zahl der G und C. Daraus [`MateQc::gc_percent`].
    pub gc_by_len: std::collections::BTreeMap<usize, Vec<u64>>,
    /// `adapter[a * MAX_CYCLE + p]`: Reads, in denen Adapter a zuerst an Stelle p beginnt.
    pub adapter: Vec<u64>,
    /// Reads nach Zahl der Telomer-Wiederholungen (Maximum aus TTAGGG und CCCTAA).
    pub telomere: Vec<u64>,
    /// Reads mit GC-Anteil von 48 bis 52 % einschließlich (Bezug der TelSeq-Schätzung).
    pub gc_48_52: u64,
    /// Wiederholte Reads und Qualität je Kachel; nur aus Reads mit Namen.
    pub repeats: crate::repeats::Repeats,
}

impl Default for MateQc {
    fn default() -> Self {
        MateQc {
            reads: 0,
            bases: 0,
            cycles: 0,
            qual: vec![0; MAX_CYCLE * (MAX_QUAL + 1)],
            base: vec![0; MAX_CYCLE * 5],
            mean_qual: vec![0; MAX_QUAL + 1],
            gc_by_len: std::collections::BTreeMap::new(),
            adapter: vec![0; ADAPTERS.len() * MAX_CYCLE],
            telomere: vec![0; MAX_TEL + 1],
            gc_48_52: 0,
            repeats: Default::default(),
        }
    }
}

/// Lesequalität für erste und zweite Reads.
#[derive(Debug, Clone, Default)]
pub struct ReadQc {
    pub mates: [MateQc; 2],
}

const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = code(i as u8);
        i += 1;
    }
    t
};

const fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

const fn kmer(s: &[u8; ADAPTER_LEN]) -> u32 {
    let mut v = 0u32;
    let mut i = 0;
    while i < ADAPTER_LEN {
        v = (v << 2) | code(s[i]) as u32;
        i += 1;
    }
    v
}

const ADAPTER_CODES: [u32; ADAPTERS.len()] = {
    let mut out = [0u32; ADAPTERS.len()];
    let mut i = 0;
    while i < ADAPTERS.len() {
        out[i] = kmer(ADAPTERS[i].1);
        i += 1;
    }
    out
};

/// Zwei Basen je Byte der BAM als Codes 0 bis 4, für den Vorwärts- und den Gegenstrang (dort
/// vertauscht und ergänzt).
const PAIRS: [[[u8; 2]; 256]; 2] = {
    // Codes der 16 BAM-Basen: A = 1, C = 2, G = 4, T = 8, alles andere zählt als N.
    const fn one(x: usize) -> u8 {
        match x {
            1 => 0,
            2 => 1,
            4 => 2,
            8 => 3,
            _ => 4,
        }
    }
    const fn complement(c: u8) -> u8 {
        if c < 4 { 3 - c } else { 4 }
    }
    let mut t = [[[0u8; 2]; 256]; 2];
    let mut i = 0;
    while i < 256 {
        let (a, b) = (one(i >> 4), one(i & 15));
        t[0][i] = [a, b];
        t[1][i] = [complement(b), complement(a)];
        i += 1;
    }
    t
};

/// Vier Basen (je zwei Bit) in einem Byte.
const fn four(s: &[u8], at: usize) -> u8 {
    code(s[at]) << 6 | code(s[at + 1]) << 4 | code(s[at + 2]) << 2 | code(s[at + 3])
}

/// Kleine Zähler für höchstens 255 Reads; sie passen in den schnellsten Zwischenspeicher.
#[derive(Debug, Clone, Default)]
struct Small {
    reads: u8,
    /// `[b * MAX_CYCLE + c]`, b = A, C, G, T, N
    base: Vec<u8>,
    /// je Zyklus eine Zeile über die Qualitäten
    qual: Vec<[u8; MAX_QUAL + 1]>,
}

/// Zählt dasselbe wie [`ReadQc::add_record`], mehrfach schneller: Basen je Zyklus zuerst in
/// kleinen Zählern für bis zu 255 Reads, Adapter und Telomere nur in Reads genau gesucht, in
/// denen ein schneller Vergleich über den ganzen Read einen Treffer möglich macht. Das Ergebnis
/// steht nach [`ReadCounter::finish`] fest.
#[derive(Debug, Clone, Default)]
pub struct ReadCounter {
    qc: ReadQc,
    small: [Small; 2],
    codes: Vec<u8>,
    fours: Vec<u8>,
}

impl ReadCounter {
    /// Wie [`ReadQc::add_record`].
    pub fn add_record(&mut self, rec: &[u8]) {
        if rec.len() < 32 {
            return;
        }
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        if flag & 0x900 != 0 {
            return;
        }
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let n = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
        let seq_at = 32 + rec[8] as usize + 4 * n_cigar;
        let qual_at = seq_at + n.div_ceil(2);
        if qual_at + n > rec.len() {
            return;
        }
        if n == 0 || n > MAX_CYCLE {
            self.qc.add_record(rec, &mut self.codes, &mut self.fours);
            return;
        }
        let packed = &rec[seq_at..qual_at];
        let qual = &rec[qual_at..qual_at + n];
        let name = rec.get(32..31 + rec[8] as usize).unwrap_or(&[]);
        let reverse = flag & 0x10 != 0;
        let mate = (flag & 0x1 != 0 && flag & 0x80 != 0) as usize;
        self.codes.resize(2 * packed.len(), 0);
        let pairs = &PAIRS[reverse as usize];
        if reverse {
            for (o, p) in self.codes.as_chunks_mut::<2>().0.iter_mut().zip(packed.iter().rev()) {
                *o = pairs[*p as usize];
            }
        } else {
            for (o, p) in self.codes.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
                *o = pairs[*p as usize];
            }
        }
        // bei ungerader Länge ist das letzte Halbbyte leer; auf dem Gegenstrang steht es vorn
        let from = if reverse { n % 2 } else { 0 };
        let qual = if qual[0] == 0xff { &[] } else { qual };
        self.count(mate, name, from..from + n, qual, 0, reverse);
    }

    /// Wie [`ReadQc::add_named`]: Basen als Buchstaben, Qualität mit 33 als Null.
    pub fn add_named(&mut self, mate: usize, name: &[u8], seq: &[u8], qual: &[u8]) {
        let n = seq.len();
        if n == 0 || n > MAX_CYCLE || !(qual.is_empty() || qual.len() == n) {
            return self.qc.add_named(mate, name, seq, qual);
        }
        self.codes.resize(n, 0);
        for (o, b) in self.codes.iter_mut().zip(seq) {
            *o = CODE[*b as usize];
        }
        self.count(mate.min(1), name, 0..n, qual, 33, false);
    }

    /// Zählt den Read, dessen Codes in `self.codes[at]` stehen.
    fn count(&mut self, mate: usize, name: &[u8], at: std::ops::Range<usize>, qual: &[u8], zero: u8, reverse: bool) {
        let codes = &self.codes[at];
        let n = codes.len();
        if self.small[mate].reads == u8::MAX {
            Self::flush(&mut self.small[mate], &mut self.qc.mates[mate]);
        }
        let m = &mut self.qc.mates[mate];
        let small = &mut self.small[mate];
        small.base.resize(5 * MAX_CYCLE, 0);
        small.reads += 1;
        for (b, lane) in small.base.as_chunks_mut::<MAX_CYCLE>().0.iter_mut().enumerate() {
            for (x, c) in lane.iter_mut().zip(codes) {
                *x += (*c == b as u8) as u8;
            }
        }
        let (mut gc, mut called) = (0u32, 0u32);
        for part in codes.chunks(128) {
            let (mut g, mut k) = (0u8, 0u8);
            for c in part {
                g += (*c == 1 || *c == 2) as u8;
                k += (*c < 4) as u8;
            }
            gc += g as u32;
            called += k as u32;
        }
        m.reads += 1;
        m.bases += n as u64;
        m.cycles = m.cycles.max(n);
        m.gc_by_len.entry(n).or_insert_with(|| vec![0; n + 1])[gc as usize] += 1;
        if called > 0 && 100 * gc >= 48 * called && 100 * gc <= 52 * called {
            m.gc_48_52 += 1;
        }

        if !qual.is_empty() {
            if small.qual.len() < n {
                small.qual.resize(n, [0; MAX_QUAL + 1]);
            }
            let mut sum = 0usize;
            let mut one = |row: &mut [u8; MAX_QUAL + 1], q: u8| {
                let q = (q.saturating_sub(zero) as usize).min(MAX_QUAL);
                sum += q;
                row[q] += 1;
            };
            if reverse {
                small.qual.iter_mut().zip(qual.iter().rev()).for_each(|(r, q)| one(r, *q));
            } else {
                small.qual.iter_mut().zip(qual).for_each(|(r, q)| one(r, *q));
            }
            m.mean_qual[sum / n] += 1;
        }

        // Adapter und Telomer-Wiederholungen: erst je Stelle vier Basen in ein Byte, dann überall
        // zugleich vergleichen. N zählt hier als A; das gibt nur überzählige Treffer.
        let mut hit = 0u8;
        if n >= 6 {
            self.fours.resize(n - 3, 0);
            let w = codes.iter().zip(&codes[1..]).zip(&codes[2..]).zip(&codes[3..]);
            for (o, (((a, b), c), d)) in self.fours.iter_mut().zip(w) {
                *o = (a & 3) << 6 | (b & 3) << 4 | (c & 3) << 2 | (d & 3);
            }
            let f = &self.fours[..];
            const TEL: [[u8; 2]; 2] = [[four(b"TTAGGG", 0), four(b"TTAGGG", 2)], [four(b"CCCTAA", 0), four(b"CCCTAA", 2)]];
            for (a, b) in f.iter().zip(&f[2..]) {
                hit |= ((*a == TEL[0][0]) & (*b == TEL[0][1])) as u8 | ((*a == TEL[1][0]) & (*b == TEL[1][1])) as u8;
            }
            if n >= ADAPTER_LEN {
                // acht der zwölf Basen reichen: zufällig passt das bei gut einem von 100 Reads
                const STARTS: [[u8; 2]; ADAPTERS.len()] = {
                    let mut t = [[0; 2]; ADAPTERS.len()];
                    let mut i = 0;
                    while i < t.len() {
                        t[i] = [four(ADAPTERS[i].1, 0), four(ADAPTERS[i].1, 4)];
                        i += 1;
                    }
                    t
                };
                for (a, b) in f.iter().zip(&f[4..]) {
                    for s in &STARTS {
                        hit |= ((*a == s[0]) & (*b == s[1])) as u8;
                    }
                }
            }
        }
        if hit != 0 {
            m.motifs(codes.iter().copied());
        } else {
            m.telomere[0] += 1;
        }
        let q = |q: &u8| q.saturating_sub(zero).min(MAX_QUAL as u8);
        if reverse {
            m.repeats.add(name, codes, qual.iter().rev().map(q));
        } else {
            m.repeats.add(name, codes, qual.iter().map(q));
        }
    }

    fn flush(small: &mut Small, m: &mut MateQc) {
        if small.reads == 0 {
            return;
        }
        for (b, lane) in small.base.as_chunks_mut::<MAX_CYCLE>().0.iter_mut().enumerate() {
            for (c, x) in lane.iter_mut().enumerate().take(m.cycles) {
                m.base[c * 5 + b] += *x as u64;
                *x = 0;
            }
        }
        for (row, all) in small.qual.iter_mut().zip(m.qual.as_chunks_mut::<{ MAX_QUAL + 1 }>().0) {
            for (x, t) in row.iter_mut().zip(all) {
                *t += *x as u64;
                *x = 0;
            }
        }
        small.reads = 0;
    }

    pub fn finish(mut self) -> ReadQc {
        for (s, m) in self.small.iter_mut().zip(&mut self.qc.mates) {
            Self::flush(s, m);
        }
        self.qc
    }
}

impl MateQc {
    /// Adapter-Anfänge und Telomer-Wiederholungen eines Reads aus Codes 0 bis 4.
    fn motifs(&mut self, codes: impl Iterator<Item = u8>) {
        const MASK: u32 = (1 << (2 * ADAPTER_LEN)) - 1;
        const TTAGGG: u32 = 0b11_11_00_10_10_10;
        const CCCTAA: u32 = 0b01_01_01_11_00_00;
        let (mut kmer, mut valid) = (0u32, 0usize);
        let mut found = 0u32;
        // Nicht überlappend wie TelSeq: ein Treffer zählt nur, wenn er hinter dem letzten beginnt.
        let (mut tel_t, mut tel_c, mut next_t, mut next_c) = (0usize, 0usize, 0usize, 0usize);
        for (i, k) in codes.enumerate() {
            if k > 3 {
                valid = 0;
                continue;
            }
            kmer = ((kmer << 2) | k as u32) & MASK;
            valid += 1;
            if valid >= 6 {
                let six = kmer & 0xfff;
                let at = i + 1 - 6;
                if six == TTAGGG && at >= next_t {
                    tel_t += 1;
                    next_t = i + 1;
                } else if six == CCCTAA && at >= next_c {
                    tel_c += 1;
                    next_c = i + 1;
                }
                if valid >= ADAPTER_LEN && found != (1 << ADAPTERS.len()) - 1 {
                    for (a, &want) in ADAPTER_CODES.iter().enumerate() {
                        if kmer == want && found & (1 << a) == 0 {
                            found |= 1 << a;
                            let start = (i + 1 - ADAPTER_LEN).min(MAX_CYCLE - 1);
                            self.adapter[a * MAX_CYCLE + start] += 1;
                        }
                    }
                }
            }
        }
        self.telomere[tel_t.max(tel_c).min(MAX_TEL)] += 1;
    }

    /// Zählt einen Read. `qual` als Phred+33, wie in der FASTQ.
    pub fn add(&mut self, seq: &[u8], qual: &[u8]) {
        let n = seq.len();
        self.reads += 1;
        self.bases += n as u64;
        self.cycles = self.cycles.max(n.min(MAX_CYCLE));
        let mut acgt = [0u32; 5];
        let base = &mut self.base[..];
        for (i, &b) in seq.iter().enumerate() {
            let k = CODE[b as usize];
            acgt[k as usize] += 1;
            base[i.min(MAX_CYCLE - 1) * 5 + k as usize] += 1;
        }
        self.motifs(seq.iter().map(|b| CODE[*b as usize]));
        let mut sum = 0u64;
        let qh = &mut self.qual[..];
        for (i, &q) in qual.iter().take(n).enumerate() {
            let q = (q.saturating_sub(33) as usize).min(MAX_QUAL);
            sum += q as u64;
            qh[i.min(MAX_CYCLE - 1) * (MAX_QUAL + 1) + q] += 1;
        }
        if n > 0 && qual.len() >= n {
            // Abgerundet wie FastQC (ganzzahlige Division).
            let mean = (sum / n as u64) as usize;
            self.mean_qual[mean.min(MAX_QUAL)] += 1;
        }
        if n > 0 {
            self.gc_by_len.entry(n).or_insert_with(|| vec![0; n + 1])
                [(acgt[1] + acgt[2]) as usize] += 1;
        }
        let called = acgt[0] + acgt[1] + acgt[2] + acgt[3];
        if called > 0 {
            let gc = acgt[1] + acgt[2];
            // Ganzzahlig, damit es nicht an der Rundung hängt: 0,48 ≤ gc/called ≤ 0,52.
            if 100 * gc >= 48 * called && 100 * gc <= 52 * called {
                self.gc_48_52 += 1;
            }
        }
    }

    fn merge(&mut self, o: &MateQc) {
        self.reads += o.reads;
        self.bases += o.bases;
        self.cycles = self.cycles.max(o.cycles);
        self.gc_48_52 += o.gc_48_52;
        self.repeats.merge(&o.repeats);
        for (len, counts) in &o.gc_by_len {
            let mine = self
                .gc_by_len
                .entry(*len)
                .or_insert_with(|| vec![0; counts.len()]);
            for (x, y) in mine.iter_mut().zip(counts) {
                *x += y;
            }
        }
        for (a, b) in [
            (&mut self.qual, &o.qual),
            (&mut self.base, &o.base),
            (&mut self.mean_qual, &o.mean_qual),
            (&mut self.adapter, &o.adapter),
            (&mut self.telomere, &o.telomere),
        ] {
            for (x, y) in a.iter_mut().zip(b.iter()) {
                *x += y;
            }
        }
    }

    /// Reads je ganzem Prozent GC (0 bis 100). Ein Read mit g von n Basen G oder C steht für
    /// den Bereich (g ± 0,5) / n und wird anteilig auf die Prozente verteilt, die dieser Bereich
    /// überdeckt (Fach p reicht von p − 0,5 bis p + 0,5 %). Ohne diese Verteilung entsteht bei
    /// festen Read-Längen ein Kamm, weil manche Prozente zwei mögliche Werte bekommen und andere
    /// einen. FastQC glättet aus demselben Grund, mit anderen Gewichten.
    pub fn gc_percent(&self) -> Vec<f64> {
        let mut out = vec![0.0f64; 101];
        for (&len, counts) in &self.gc_by_len {
            let l = len as f64;
            for (g, &k) in counts.iter().enumerate() {
                if k == 0 {
                    continue;
                }
                let lo = ((g as f64 - 0.5) * 100.0 / l).max(0.0);
                let hi = ((g as f64 + 0.5) * 100.0 / l).min(100.0);
                let first = (lo + 0.5).floor().max(0.0) as usize;
                let last = ((hi + 0.5).ceil() as usize).min(100);
                for (p, slot) in out.iter_mut().enumerate().take(last + 1).skip(first) {
                    let a = lo.max(p as f64 - 0.5);
                    let b = hi.min(p as f64 + 0.5);
                    if b > a {
                        *slot += k as f64 * (b - a) / (hi - lo);
                    }
                }
            }
        }
        out
    }

    /// Reads mit mindestens `k` Telomer-Wiederholungen.
    pub fn telomeric(&self, k: usize) -> u64 {
        self.telomere[k.min(MAX_TEL)..].iter().sum()
    }
}

impl ReadQc {
    /// Zählt einen Read; `mate` 0 für erste oder einzelne Reads, 1 für zweite.
    pub fn add(&mut self, mate: usize, seq: &[u8], qual: &[u8]) {
        self.mates[mate.min(1)].add(seq, qual);
    }

    /// Zählt eine Hauptzeile einer BAM (roher Satz ohne Längenfeld): der Read wie aus dem
    /// Sequenzierer, also auf dem Gegenstrang zurück umgedreht. Ergibt dieselben Zahlen wie aus
    /// der FASTQ. Neben- und Ergänzungszeilen zählen nicht. Die Puffer gehören dem Aufrufer.
    pub fn add_record(&mut self, rec: &[u8], seq: &mut Vec<u8>, qual: &mut Vec<u8>) {
        const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        if rec.len() < 32 {
            return;
        }
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        if flag & 0x900 != 0 {
            return;
        }
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let n = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
        let seq_at = 32 + rec[8] as usize + 4 * n_cigar;
        let qual_at = seq_at + n.div_ceil(2);
        if qual_at + n > rec.len() {
            return;
        }
        let packed = &rec[seq_at..qual_at];
        let q = &rec[qual_at..qual_at + n];
        seq.clear();
        qual.clear();
        for i in 0..n {
            let b = packed[i / 2];
            let c = if i % 2 == 0 { b >> 4 } else { b & 0xf };
            seq.push(BASES[c as usize]);
        }
        if q.first().is_some_and(|&x| x != 0xff) {
            qual.extend(q.iter().map(|x| x.saturating_add(33)));
        }
        if flag & 0x10 != 0 {
            seq.reverse();
            for b in seq.iter_mut() {
                *b = match *b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    x => x,
                };
            }
            qual.reverse();
        }
        let mate = (flag & 0x1 != 0 && flag & 0x80 != 0) as usize;
        let name = rec.get(32..31 + rec[8] as usize).unwrap_or(&[]);
        self.add_named(mate, name, seq, qual);
    }

    /// Wie [`ReadQc::add`], mit dem Namen des Reads (ohne `/1` und ohne Zusätze): Er bestimmt die
    /// Kachel und die Stichprobe für wiederholte Reads.
    pub fn add_named(&mut self, mate: usize, name: &[u8], seq: &[u8], qual: &[u8]) {
        self.add(mate, seq, qual);
        if !seq.is_empty() {
            let codes: Vec<u8> = seq.iter().map(|b| CODE[*b as usize]).collect();
            let q = qual.iter().map(|q| q.saturating_sub(33).min(MAX_QUAL as u8));
            self.mates[mate.min(1)].repeats.add(name, &codes, q.take(MAX_CYCLE));
        }
    }

    pub fn merge(&mut self, other: &ReadQc) {
        for (a, b) in self.mates.iter_mut().zip(other.mates.iter()) {
            a.merge(b);
        }
    }

    /// Telomerlänge in kb nach TelSeq: telomerische Reads je Read mit 48 bis 52 % GC, mal Basen
    /// des Genoms mit diesem GC-Anteil, durch 46 Enden und 1000. Beide Reads zählen zusammen.
    /// `None`, wenn es keine Bezugsreads gibt.
    pub fn telomere_kb(&self, k: usize) -> Option<f64> {
        let tel: u64 = self.mates.iter().map(|m| m.telomeric(k)).sum();
        let gc: u64 = self.mates.iter().map(|m| m.gc_48_52).sum();
        (gc > 0).then_some(tel as f64 / gc as f64 * TEL_GENOME_GC_BASES / TEL_ENDS / 1000.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Der schnelle Zähler gibt dasselbe wie der einfache: zufällige Reads aller Längen, mit N,
    /// Adaptern, Telomeren, ohne Qualität und auf beiden Strängen.
    #[test]
    fn fast_counter_equals_plain() {
        let mut x = 88172645463325252u64;
        let mut rnd = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) % n
        };
        let (mut plain, mut fast) = (ReadQc::default(), ReadCounter::default());
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for i in 0..6000 {
            let n = match i % 7 {
                0 => rnd(20),
                1 => 480 + rnd(60),
                _ => 100 + rnd(60),
            } as usize;
            let mut seq: Vec<u8> = (0..n).map(|_| [1, 2, 4, 8][rnd(4) as usize]).collect();
            if i % 5 == 0 {
                let motif: Vec<u8> = match rnd(3) {
                    0 => ADAPTERS[rnd(7) as usize].1.to_vec(),
                    1 => b"TTAGGG".repeat(1 + rnd(20) as usize),
                    _ => b"CCCTAA".repeat(1 + rnd(20) as usize),
                };
                let at = rnd(n as u64 + 1) as usize;
                for (s, m) in seq[at..].iter_mut().zip(motif) {
                    *s = 1 << code(m);
                }
            }
            if i % 4 == 0 && n > 0 {
                seq[rnd(n as u64) as usize] = [15, 0, 5][rnd(3) as usize];
            }
            let flag = [0u16, 16, 65, 81, 129, 145, 1024 + 145, 256, 2048][rnd(9) as usize];
            let name = format!("A:1:F:{}:{}:5:{i}\0", 1 + i % 2, 1101 + i % 3);
            let mut rec = vec![0u8; 32];
            rec[8] = name.len() as u8;
            rec[14..16].copy_from_slice(&flag.to_le_bytes());
            rec[16..20].copy_from_slice(&(n as u32).to_le_bytes());
            rec.extend(name.as_bytes());
            rec.extend(seq.chunks(2).map(|c| c[0] << 4 | c.get(1).unwrap_or(&0)));
            let none = i % 50 == 0;
            rec.extend((0..n).map(|_| if none { 255 } else { rnd(97) as u8 }));
            plain.add_record(&rec, &mut a, &mut b);
            fast.add_record(&rec);
        }
        assert_eq!(format!("{:?}", fast.finish()), format!("{plain:?}"));
    }

    #[test]
    fn counts_bases_quality_gc() {
        let mut q = ReadQc::default();
        q.add(0, b"ACGTN", b"IIII#");
        let m = &q.mates[0];
        assert_eq!(m.reads, 1);
        assert_eq!(m.cycles, 5);
        assert_eq!(m.base[0], 1); // A im Zyklus 0
        assert_eq!(m.base[4 * 5 + 4], 1); // N im Zyklus 4
        assert_eq!(m.qual[40], 1); // I = 40
        assert_eq!(m.qual[4 * (MAX_QUAL + 1) + 2], 1); // # = 2
        let gc = m.gc_percent();
        assert!((gc.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        // 2 von 5 Basen G oder C: Bereich 30 bis 50 %.
        assert!(gc[40] > 0.0 && gc[29] == 0.0 && gc[51] == 0.0);
        assert_eq!(m.gc_48_52, 1);
        assert_eq!(m.mean_qual[32], 1); // (4*40+2)/5 = 32,4 abgerundet
    }

    #[test]
    fn finds_adapter_once_at_first_position() {
        let mut q = ReadQc::default();
        let read = b"CCCCAGATCGGAAGAGCACAGATCGGAAGAGC";
        q.add(1, read, &vec![b'I'; read.len()]);
        let m = &q.mates[1];
        assert_eq!(m.adapter[4], 1);
        assert_eq!(m.adapter.iter().sum::<u64>(), 1);
    }

    #[test]
    fn telomere_repeats_and_estimate() {
        let mut q = ReadQc::default();
        let tel = b"TTAGGG".repeat(8);
        q.add(0, &tel, &vec![b'I'; tel.len()]);
        let rc = b"CCCTAA".repeat(7);
        q.add(1, &rc, &vec![b'I'; rc.len()]);
        q.add(0, b"ACGTACGTGC", b"IIIIIIIIII");
        assert_eq!(q.mates[0].telomere[8], 1);
        assert_eq!(q.mates[1].telomere[7], 1);
        assert_eq!(q.mates[0].telomeric(TEL_K) + q.mates[1].telomeric(TEL_K), 2);
        let kb = q.telomere_kb(TEL_K).unwrap();
        assert!((kb - TEL_GENOME_GC_BASES / TEL_ENDS / 1000.0).abs() < 1e-6);
    }

    #[test]
    fn telomere_not_overlapping_and_after_n() {
        let mut q = ReadQc::default();
        // TTAGGGTTAGGG mit N dazwischen: zwei Treffer; überlappend gäbe es nicht mehr.
        q.add(0, b"TTAGGGNTTAGGGTTAGG", b"IIIIIIIIIIIIIIIIII");
        assert_eq!(q.mates[0].telomere[2], 1);
    }

    /// Rechenzeit je Base, `cargo test --release -p gc-bam zeit_je_base -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn zeit_je_base() {
        let mut x = 12345u64;
        let reads: Vec<Vec<u8>> = (0..200_000)
            .map(|_| {
                (0..150)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        b"ACGT"[(x & 3) as usize]
                    })
                    .collect()
            })
            .collect();
        let qual = vec![b'F'; 150];
        let mut q = ReadQc::default();
        let t = std::time::Instant::now();
        for r in &reads {
            q.add(0, r, &qual);
        }
        let ns = t.elapsed().as_nanos() as f64 / (reads.len() * 150) as f64;
        println!("{ns:.2} ns je Base");
    }

    #[test]
    fn merge_is_order_independent() {
        let reads: [&[u8]; 3] = [b"ACGTTTAGGG", b"GGGGGGGGGGGGGG", b"NNNACGT"];
        let mut all = ReadQc::default();
        for r in reads {
            all.add(0, r, &vec![b'5'; r.len()]);
        }
        let mut a = ReadQc::default();
        let mut b = ReadQc::default();
        a.add(0, reads[2], &vec![b'5'; reads[2].len()]);
        b.add(0, reads[0], &vec![b'5'; reads[0].len()]);
        b.add(0, reads[1], &vec![b'5'; reads[1].len()]);
        b.merge(&a);
        assert_eq!(format!("{:?}", b.mates[0]), format!("{:?}", all.mates[0]));
    }
}

#[cfg(test)]
mod speed {
    use super::*;
    /// Tempo beider Zähler, von Hand: `cargo test --release speed -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn speed() {
        let mut x = 88172645463325252u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x >> 20
        };
        let recs: Vec<Vec<u8>> = (0..4000)
            .map(|i| {
                let name = format!("A00217:77:HFJWFDSXX:{}:{}:{}:{i}\0", 1 + i % 4, 1101 + i % 78, 1000 + i);
                let mut rec = vec![0u8; 32];
                rec[8] = name.len() as u8;
                let flag = [65u16, 81, 129, 145][i % 4];
                rec[14..16].copy_from_slice(&flag.to_le_bytes());
                rec[16..20].copy_from_slice(&150u32.to_le_bytes());
                rec.extend(name.as_bytes());
                rec.extend((0..75).map(|_| (1u8 << (rnd() % 4)) << 4 | 1 << (rnd() % 4)));
                rec.extend((0..150).map(|_| 30 + (rnd() % 8) as u8));
                rec
            })
            .collect();
        for _ in 0..3 {
            let t = std::time::Instant::now();
            let (mut q, mut a, mut b) = (ReadQc::default(), Vec::new(), Vec::new());
            for _ in 0..50 {
                recs.iter().for_each(|r| q.add_record(r, &mut a, &mut b));
            }
            let plain = t.elapsed();
            let t = std::time::Instant::now();
            let mut f = ReadCounter::default();
            for _ in 0..50 {
                recs.iter().for_each(|r| f.add_record(r));
            }
            let f = f.finish();
            let fast = t.elapsed();
            assert_eq!(f.mates[0].bases, q.mates[0].bases);
            println!("ns/read: plain {} fast {}", plain.as_nanos() / 200_000, fast.as_nanos() / 200_000);
        }
    }
}
