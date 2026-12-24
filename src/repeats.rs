//! Repeated reads like FastQC: how often the same read occurs, which sequences are frequent, and
//! the quality of each tile of the flow cell.
//!
//! FastQC follows the first 100,000 different sequences of a file. In a BAM sorted by position
//! these all come from one place, and the answer depends on the order. Here a hash decides which
//! reads and sequences are looked at, so the sample is spread over the whole file and the result
//! is the same for every order, every number of threads and for FASTQ and BAM.
use crate::readqc::ADAPTERS;
use std::collections::{BTreeMap, HashMap};
use std::hash::BuildHasherDefault;

/// Bases from the start of a read that are compared (as FastQC does with reads over 75 bases).
pub const PREFIX: usize = 50;
/// Different sequences whose occurrences are counted, at most. On chr20 of HG002 (8.3 million
/// reads per mate, 85.93 % remain by a full count) 100,000 gave 86.90 %, a deviation expected from
/// so few of the sequences that occur ten times and more.
pub const MAX_SEQUENCES: usize = 400_000;
/// Reads in the sample for frequent sequences, at most.
pub const MAX_SAMPLE: usize = 200_000;
/// From this share of the reads on a sequence is called frequent (FastQC: 0.1 %).
pub const FREQUENT: f64 = 0.001;
/// Fewest times a frequent sequence must be in the sample.
pub const FREQUENT_MIN: usize = 10;
/// One read in so many goes into the quality per tile.
pub const TILE_SAMPLE: u64 = 16;
/// Lower ends of the duplication levels.
pub const LEVELS: [u32; 15] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 50, 100, 500, 1000, 5000];

fn mix(mut x: u64) -> u64 {
    x ^= x >> 32;
    x = x.wrapping_mul(0xd6e8_feb8_6659_fd93);
    x ^= x >> 32;
    x = x.wrapping_mul(0xd6e8_feb8_6659_fd93);
    x ^ (x >> 32)
}

/// Hash of a read name. The bytes are read in little-endian order on every platform.
pub fn name_hash(name: &[u8]) -> u64 {
    let (words, rest) = name.as_chunks::<8>();
    let mut h = name.len() as u64;
    for w in words {
        h = (h.rotate_left(23) ^ u64::from_le_bytes(*w)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
    let mut last = [0u8; 8];
    last[..rest.len()].copy_from_slice(rest);
    mix((h.rotate_left(23) ^ u64::from_le_bytes(last)).wrapping_mul(0x9e37_79b9_7f4a_7c15))
}

fn key_hash(k: u128) -> u64 {
    mix((k as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ mix((k >> 64) as u64 ^ 0x5bd1_e995))
}

/// [`key_hash`] for the table of sequences. All its keys start with the same bits, which the
/// table uses to tell entries apart, so the halves are swapped.
#[derive(Debug, Clone, Copy, Default)]
pub struct KeyHash(u64);

impl std::hash::Hasher for KeyHash {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("only u128 keys")
    }
    fn write_u128(&mut self, k: u128) {
        self.0 = key_hash(k).rotate_left(32);
    }
}

/// The first bases of a read as a number: two bits each, the length above them. `None` with an N.
pub fn prefix(codes: &[u8]) -> Option<u128> {
    let c = &codes[..codes.len().min(PREFIX)];
    if c.is_empty() || c.iter().fold(0, |a, b| a | b) > 3 {
        return None;
    }
    let mut k = 0u128;
    for part in c.chunks(32) {
        let w = part.iter().fold(0u64, |w, b| w << 2 | *b as u64);
        k = k << (2 * part.len()) | w as u128;
    }
    Some(k | (c.len() as u128) << 120)
}

/// The sequence of [`prefix`] as letters.
pub fn letters(k: u128) -> String {
    let n = (k >> 120) as usize;
    (0..n).rev().map(|i| b"ACGT"[(k >> (2 * i)) as usize & 3] as char).collect()
}

/// Lane and tile from an Illumina read name.
pub fn tile(name: &[u8]) -> Option<(u32, u32)> {
    let f: Vec<&[u8]> = name.split(|b| *b == b':').collect();
    let (lane, tile) = match f.len() {
        7.. => (f[3], f[4]),
        5..=6 => (f[1], f[2]),
        _ => return None,
    };
    let number = |b: &[u8]| std::str::from_utf8(b).ok()?.parse().ok();
    Some((number(lane)?, number(tile)?))
}

/// Sums of the quality per cycle of one tile.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Tile {
    pub reads: u64,
    /// sum of the qualities and number of bases per cycle
    pub cycles: Vec<(u64, u64)>,
}

#[derive(Debug, Clone, Default)]
pub struct Repeats {
    /// reads looked at (without N in the first bases)
    pub reads: u64,
    /// sequences whose hash starts with `seq_level` zero bits, with all their occurrences
    pub sequences: HashMap<u128, u64, BuildHasherDefault<KeyHash>>,
    pub seq_level: u32,
    /// reads whose name hash starts with `sample_level` zero bits
    pub sample: Vec<(u64, u128)>,
    pub sample_level: u32,
    pub tiles: BTreeMap<(u32, u32), Tile>,
}

fn kept(hash: u64, level: u32) -> bool {
    hash.leading_zeros() >= level
}

/// A frequent sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Frequent {
    pub key: u128,
    pub share: f64,
}

/// How often reads repeat.
#[derive(Debug, Clone, PartialEq)]
pub struct Levels {
    /// share of all reads per level of [`LEVELS`]
    pub reads: [f64; LEVELS.len()],
    /// share of the reads that would remain if every sequence were kept once
    pub remaining: f64,
    /// counted completely, not estimated from a sample
    pub exact: bool,
}

impl Repeats {
    /// `qual`: qualities from the first cycle on, without offset.
    pub fn add(&mut self, name: &[u8], codes: &[u8], qual: impl Iterator<Item = u8>) {
        let h = name_hash(name);
        if h.is_multiple_of(TILE_SAMPLE) {
            self.add_tile(name, qual);
        }
        let Some(k) = prefix(codes) else { return };
        self.reads += 1;
        if kept(h, self.sample_level) {
            self.sample.push((h, k));
            self.shrink_sample();
        }
        if kept(key_hash(k), self.seq_level) {
            *self.sequences.entry(k).or_insert(0) += 1;
            self.shrink_sequences();
        }
    }

    #[cold]
    fn add_tile(&mut self, name: &[u8], qual: impl Iterator<Item = u8>) {
        let Some(at) = tile(name) else { return };
        let mut qual = qual.peekable();
        if qual.peek().is_none() {
            return;
        }
        let t = self.tiles.entry(at).or_default();
        t.reads += 1;
        for c in &mut t.cycles {
            let Some(q) = qual.next() else { return };
            c.0 += q as u64;
            c.1 += 1;
        }
        t.cycles.extend(qual.map(|q| (q as u64, 1)));
    }

    fn shrink_sample(&mut self) {
        while self.sample.len() > MAX_SAMPLE {
            self.sample_level += 1;
            self.sample.retain(|x| kept(x.0, self.sample_level));
        }
    }

    fn shrink_sequences(&mut self) {
        while self.sequences.len() > MAX_SEQUENCES {
            self.seq_level += 1;
            self.sequences.retain(|k, _| kept(key_hash(*k), self.seq_level));
        }
    }

    pub fn merge(&mut self, o: &Repeats) {
        self.reads += o.reads;
        self.sample_level = self.sample_level.max(o.sample_level);
        self.sample.extend(&o.sample);
        self.sample.retain(|x| kept(x.0, self.sample_level));
        self.shrink_sample();
        self.seq_level = self.seq_level.max(o.seq_level);
        self.sequences.retain(|k, _| kept(key_hash(*k), self.seq_level));
        for (k, n) in &o.sequences {
            if kept(key_hash(*k), self.seq_level) {
                *self.sequences.entry(*k).or_insert(0) += n;
            }
        }
        self.shrink_sequences();
        for (at, t) in &o.tiles {
            let mine = self.tiles.entry(*at).or_default();
            mine.reads += t.reads;
            if mine.cycles.len() < t.cycles.len() {
                mine.cycles.resize(t.cycles.len(), (0, 0));
            }
            for (a, b) in mine.cycles.iter_mut().zip(&t.cycles) {
                a.0 += b.0;
                a.1 += b.1;
            }
        }
    }

    /// Sequences that make up at least [`FREQUENT`] of the reads, most frequent first.
    pub fn frequent(&self) -> Vec<Frequent> {
        let mut keys: Vec<u128> = self.sample.iter().map(|x| x.1).collect();
        keys.sort_unstable();
        let mut out: Vec<Frequent> = keys
            .chunk_by(|a, b| a == b)
            .filter(|c| c.len() >= FREQUENT_MIN)
            .map(|c| {
                let (key, c) = (c[0], c.len());
                // sequences in the other table are counted over all reads
                let share = match self.sequences.get(&key) {
                    Some(all) => *all as f64 / self.reads as f64,
                    None => c as f64 / self.sample.len() as f64,
                };
                Frequent { key, share }
            })
            .filter(|x| x.share >= FREQUENT)
            .collect();
        out.sort_by(|a, b| b.share.total_cmp(&a.share).then(a.key.cmp(&b.key)));
        out
    }

    /// Duplication levels, given [`Repeats::frequent`]; `None` without reads. A frequent sequence is rarely in the table of
    /// sequences and would weigh far too much when it is, so those come from the sample of reads.
    pub fn levels(&self, frequent: &[Frequent]) -> Option<Levels> {
        if self.reads == 0 {
            return None;
        }
        let exact = self.seq_level == 0;
        let frequent = if exact { &[] } else { frequent };
        let level = |n: f64| LEVELS.iter().rposition(|l| n >= *l as f64).unwrap_or(0);
        let mut reads = [0.0; LEVELS.len()];
        let (mut remaining, mut sampled) = (0.0, 0u64);
        for (k, n) in &self.sequences {
            if !frequent.iter().any(|f| f.key == *k) {
                reads[level(*n as f64)] += *n as f64;
                remaining += 1.0;
                sampled += n;
            }
        }
        let rest = 1.0 - frequent.iter().map(|f| f.share).sum::<f64>();
        let scale = if sampled > 0 { rest / sampled as f64 } else { 0.0 };
        reads.iter_mut().for_each(|r| *r *= scale);
        remaining *= scale;
        for f in frequent {
            reads[level(f.share * self.reads as f64)] += f.share;
            remaining += 1.0 / self.reads as f64;
        }
        Some(Levels { reads, remaining, exact })
    }
}

/// Where a frequent sequence probably comes from.
pub fn source(seq: &str) -> Option<&'static str> {
    let same = |b: char| seq.chars().filter(|c| *c == b).count() * 10 >= seq.len() * 9;
    if same('G') {
        return Some("PolyG");
    }
    if same('A') {
        return Some("PolyA");
    }
    if seq.matches("TTAGGG").count() >= 5 || seq.matches("CCCTAA").count() >= 5 {
        return Some("telomere");
    }
    ADAPTERS.iter().find(|a| std::str::from_utf8(a.1).is_ok_and(|x| seq.contains(x))).map(|a| a.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(seed: u64) -> impl FnMut(u64) -> u64 {
        let mut x = seed;
        move |n| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) % n
        }
    }

    #[test]
    fn prefix_and_letters() {
        let codes: Vec<u8> = (0..60).map(|i| (i * 7 % 4) as u8).collect();
        let k = prefix(&codes).unwrap();
        let want: String = codes[..50].iter().map(|c| b"ACGT"[*c as usize] as char).collect();
        assert_eq!(letters(k), want);
        assert_eq!(letters(prefix(&[3, 0]).unwrap()), "TA");
        assert_ne!(prefix(&[0, 0]), prefix(&[0, 0, 0]));
        assert_eq!(prefix(&[0, 4]), None);
    }

    #[test]
    fn tiles_from_names() {
        assert_eq!(tile(b"A00217:77:HFJWF:2:1123:4001:1200"), Some((2, 1123)));
        assert_eq!(tile(b"HWI-ST:3:21:100:200"), Some((3, 21)));
        assert_eq!(tile(b"V350012345L1C001R0010000001"), None);
    }

    /// 900,000 reads: half of the reads single, a fifth twice, a tenth ten times, 5 % one
    /// sequence, the rest 4 times. The estimate comes close, in every order and split.
    #[test]
    fn levels_from_a_sample() {
        let mut rnd = random(88172645463325252);
        let mut reads: Vec<Vec<u8>> = Vec::new();
        for (share, times) in [(0.5, 1), (0.2, 2), (0.15, 4), (0.1, 10), (0.05, 45_000)] {
            for _ in 0..(share * 900_000.0) as usize / times {
                let s: Vec<u8> = (0..60).map(|_| rnd(4) as u8).collect();
                reads.extend(std::iter::repeat_n(s, times));
            }
        }
        let count = |order: &[usize]| {
            let mut r = Repeats::default();
            for i in order {
                r.add(format!("A:1:F:1:{}:7:{i}", 1101 + i % 3).as_bytes(), &reads[*i], [30u8, 20].into_iter());
            }
            r
        };
        let all: Vec<usize> = (0..reads.len()).collect();
        let back: Vec<usize> = all.iter().rev().copied().collect();
        let one = count(&all);
        let mut two = count(&back[..200_000]);
        two.merge(&count(&back[200_000..]));
        assert!(one.seq_level > 0 && one.sample_level > 0);
        let f = one.frequent();
        assert_eq!(f, two.frequent());
        assert_eq!(one.levels(&f), two.levels(&f));
        assert_eq!(one.tiles, two.tiles);
        let l = one.levels(&f).unwrap();
        for (i, want) in [(0, 0.5), (1, 0.2), (3, 0.15), (9, 0.1), (14, 0.05)] {
            assert!((l.reads[i] - want).abs() < 0.01, "{i}: {:?}", l.reads);
        }
        assert!((l.remaining - 0.6475).abs() < 0.01, "{}", l.remaining);
        assert!(f.len() == 1 && (f[0].share - 0.05).abs() < 0.003, "{f:?}");
        assert_eq!(one.tiles.len(), 3);
    }

    #[test]
    fn small_input_is_exact() {
        let mut r = Repeats::default();
        for i in 0..40u32 {
            let codes: Vec<u8> = (0..30).map(|k| if i < 20 { 2 } else { (i >> (k % 6) & 1) as u8 }).collect();
            r.add(&i.to_le_bytes(), &codes, std::iter::empty());
        }
        let f = r.frequent();
        let l = r.levels(&f).unwrap();
        assert!(l.exact);
        assert_eq!((l.reads[0], l.reads[9]), (0.5, 0.5));
        assert_eq!(l.remaining, 21.0 / 40.0);
        assert_eq!((letters(f[0].key), f[0].share), ("G".repeat(30), 0.5));
        assert_eq!(source(&letters(f[0].key)), Some("PolyG"));
    }
}
