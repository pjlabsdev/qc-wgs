//! Coverage per fragment, as mosdepth counts it: where the two reads of a pair overlap, the
//! fragment counts once. The records come sorted by position; every aligned piece adds +1 and -1
//! to a ring, and the part of a read that its mate already covers is taken off again when the
//! second read arrives (it lies at or behind the current position, so the ring still holds it).
//!
//! Counted like mosdepth's default: no unmapped, secondary, QC-failed or duplicate records
//! (flag 1796), any MAPQ, supplementary alignments included, deletions not covered. Different from
//! mosdepth, the overlap is also taken off for pairs that are not flagged as proper.

use crate::qc::MAX_DEPTH;
use std::collections::HashMap;

const UNMAPPED: u16 = 0x4;
const EXCLUDE: u16 = 0x4 | 0x100 | 0x200 | 0x400;
const PAIRED: u16 = 0x1;
const PROPER: u16 = 0x2;
const MATE_UNMAPPED: u16 = 0x8;
const SUPPLEMENTARY: u16 = 0x800;

/// Largest depth with a field of its own.
pub const DEEPEST: usize = 400_000;

const RING: u64 = 1 << 22;
const MASK: u64 = RING - 1;

/// Region to average over, positions from 0, end exclusive.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub tid: usize,
    pub start: u64,
    pub end: u64,
    pub name: Option<String>,
}

/// What to measure besides the distribution.
#[derive(Debug, Clone, Default)]
pub struct Plan {
    /// Regions sorted by (tid, start).
    pub regions: Vec<Region>,
    /// Depth thresholds: bases of each region with at least this depth.
    pub thresholds: Vec<u32>,
    /// Keep runs of equal depth (per-base output).
    pub per_base: bool,
    /// Smallest MAPQ that counts (mosdepth --mapq).
    pub min_mapq: u8,
    /// Take the overlap off only for pairs flagged as proper, as mosdepth does.
    pub proper_only: bool,
}

/// Result per region.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RegionDepth {
    pub bases: u64,
    /// per threshold: positions with at least that depth
    pub at_least: Vec<u64>,
}

/// Per contig: sum, smallest and largest depth, distribution.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigDepth {
    pub length: u64,
    pub bases: u64,
    pub min: u32,
    pub max: u32,
    /// Positions per depth, as long as the largest depth needs. From [`DEEPEST`] on they count at
    /// `DEEPEST - 10`, as in mosdepth.
    pub hist: Vec<u64>,
    /// false: no record was seen on the contig
    pub seen: bool,
}

/// Run of equal depth: (start, end, depth).
pub type Run = (u32, u32, u32);
/// All runs of one contig.
pub type Runs = Vec<Run>;

type Blocks = [(u32, u32); 4];

/// First read of a pair that waits for its mate.
struct Waiting {
    end: u32,
    n: u8,
    blocks: Blocks,
    more: Vec<(u32, u32)>,
}

/// Names are hashed already; the map only needs the lower bits.
#[derive(Default, Clone, Copy)]
struct Pass(u64);
impl std::hash::Hasher for Pass {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("only u64 keys")
    }
    fn write_u64(&mut self, x: u64) {
        self.0 = x;
    }
}
type Build = std::hash::BuildHasherDefault<Pass>;

pub struct Depth {
    lengths: Vec<u64>,
    pub contigs: Vec<ContigDepth>,
    pub plan: std::sync::Arc<Plan>,
    pub regions: Vec<RegionDepth>,
    pub runs: Vec<Runs>,
    ring: Vec<i32>,
    tid: i64,
    next: u64,
    depth: i64,
    pending_end: u64,
    waiting: HashMap<u64, Waiting, Build>,
    purge_at: usize,
    /// bases taken off because both reads of a pair cover them
    pub overlap_bases: u64,
    /// of these, in pairs that are not flagged as proper: mosdepth counts them twice
    pub overlap_not_proper: u64,
    /// index of the first region that may still be open on the current contig
    open: usize,
    blocks: Vec<(u32, u32)>,
}

/// 64-bit hash of a read name (wyhash-like mixing, eight bytes at a time).
pub fn hash_name(name: &[u8]) -> u64 {
    let mut h = 0x9e37_79b9_7f4a_7c15u64 ^ name.len() as u64;
    let mix = |h: u64, v: u64| {
        let m = ((h ^ v) as u128).wrapping_mul(0xa076_1d64_78bd_642f_e703_7ed1_a0b4_28db);
        (m as u64) ^ ((m >> 64) as u64)
    };
    let (words, r) = name.as_chunks::<8>();
    for w in words {
        h = mix(h, u64::from_le_bytes(*w));
    }
    let mut last = [0u8; 8];
    last[..r.len()].copy_from_slice(r);
    mix(mix(h, u64::from_le_bytes(last)), 0xe703_7ed1_a0b4_28db)
}

impl Depth {
    pub fn new(lengths: Vec<u64>, plan: std::sync::Arc<Plan>) -> Self {
        let n = lengths.len();
        Depth {
            contigs: lengths
                .iter()
                .map(|&length| ContigDepth { length, bases: 0, min: u32::MAX, max: 0, hist: Vec::new(), seen: false })
                .collect(),
            regions: vec![RegionDepth { bases: 0, at_least: vec![0; plan.thresholds.len()] }; plan.regions.len()],
            runs: vec![Vec::new(); if plan.per_base { n } else { 0 }],
            plan,
            lengths,
            ring: vec![0; RING as usize],
            tid: -1,
            next: 0,
            depth: 0,
            pending_end: 0,
            waiting: HashMap::default(),
            purge_at: 1 << 16,
            overlap_bases: 0,
            overlap_not_proper: 0,
            open: 0,
            blocks: Vec::new(),
        }
    }

    /// Part of a file: the first record lies on contig `from` or later.
    pub fn start_at(&mut self, from: usize) {
        self.tid = from as i64 - 1;
        self.next = u64::MAX;
    }

    /// Counts one raw record (without its length field). `BamQc::push` reports unsorted input.
    pub fn push(&mut self, rec: &[u8]) {
        if rec.len() < 32 {
            return;
        }
        let i32_at = |at: usize| i32::from_le_bytes([rec[at], rec[at + 1], rec[at + 2], rec[at + 3]]);
        let (tid, pos) = (i32_at(0), i32_at(4));
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        if tid < 0 || pos < 0 || tid as usize >= self.lengths.len() || flag & UNMAPPED != 0 {
            return;
        }
        let t = tid as i64;
        if t != self.tid {
            if t < self.tid {
                return;
            }
            self.finish_contig();
            self.skip_contigs(t);
            self.begin_contig(t);
        }
        let pos = pos as u64;
        self.contigs[tid as usize].seen = true;
        if flag & EXCLUDE != 0 || rec[9] < self.plan.min_mapq || pos < self.next {
            return;
        }
        self.advance(pos);

        let l_name = rec[8] as usize;
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let cigar_at = 32 + l_name;
        if cigar_at + 4 * n_cigar > rec.len() {
            return;
        }
        let length = self.lengths[tid as usize];
        self.blocks.clear();
        let mut at = pos;
        for k in 0..n_cigar {
            let o = cigar_at + 4 * k;
            let op = u32::from_le_bytes([rec[o], rec[o + 1], rec[o + 2], rec[o + 3]]);
            let len = (op >> 4) as u64;
            match op & 0xf {
                0 | 7 | 8 => {
                    let (a, b) = (at.min(length), (at + len).min(length).min(self.next + RING - 1));
                    if b > a {
                        match self.blocks.last_mut() {
                            Some(l) if l.1 as u64 == a => l.1 = b as u32,
                            _ => self.blocks.push((a as u32, b as u32)),
                        }
                    }
                    at += len;
                }
                2 | 3 => at += len,
                _ => {}
            }
        }
        let blocks = std::mem::take(&mut self.blocks);
        for &(a, b) in &blocks {
            self.add(a, b, 1, length);
        }
        // Overlap of the pair: the first read waits, the second takes the common part off.
        let mate = i32_at(20);
        let mate_pos = i32_at(24) as i64;
        if flag & PAIRED != 0 && flag & (MATE_UNMAPPED | SUPPLEMENTARY) == 0 && mate == tid && !blocks.is_empty() && (flag & PROPER != 0 || !self.plan.proper_only) {
            let end = blocks[blocks.len() - 1].1;
            let p = pos as i64;
            if mate_pos <= p {
                let key = hash_name(&rec[32..32 + l_name]);
                if let Some(w) = self.waiting.remove(&key) {
                    let first: &[(u32, u32)] = if w.more.is_empty() { &w.blocks[..w.n as usize] } else { &w.more };
                    let (mut i, mut j) = (0, 0);
                    let mut cut: Vec<(u32, u32)> = Vec::new();
                    while i < first.len() && j < blocks.len() {
                        let (a, b) = (first[i].0.max(blocks[j].0), first[i].1.min(blocks[j].1));
                        if b > a {
                            cut.push((a, b));
                        }
                        if first[i].1 < blocks[j].1 { i += 1 } else { j += 1 }
                    }
                    for (a, b) in cut {
                        self.overlap_bases += (b - a) as u64;
                        self.overlap_not_proper += if flag & PROPER == 0 { (b - a) as u64 } else { 0 };
                        self.add(a, b, -1, length);
                    }
                } else if mate_pos == p {
                    self.wait(key, end, &blocks);
                }
            } else if mate_pos < end as i64 {
                self.wait(hash_name(&rec[32..32 + l_name]), end, &blocks);
            }
        }
        self.blocks = blocks;
    }

    fn wait(&mut self, key: u64, end: u32, blocks: &[(u32, u32)]) {
        if self.waiting.len() >= self.purge_at {
            // mates that were filtered out never come; drop what lies behind us
            let next = self.next;
            self.waiting.retain(|_, w| w.end as u64 > next);
            self.purge_at = (2 * self.waiting.len()).max(1 << 16);
        }
        let mut w = Waiting { end, n: 0, blocks: [(0, 0); 4], more: Vec::new() };
        if blocks.len() <= 4 {
            w.n = blocks.len() as u8;
            w.blocks[..blocks.len()].copy_from_slice(blocks);
        } else {
            w.more = blocks.to_vec();
        }
        self.waiting.insert(key, w);
    }

    fn add(&mut self, a: u32, b: u32, by: i32, length: u64) {
        self.ring[(a as u64 & MASK) as usize] += by;
        if (b as u64) < length {
            self.ring[(b as u64 & MASK) as usize] -= by;
            self.pending_end = self.pending_end.max(b as u64 + 1);
        } else {
            self.pending_end = self.pending_end.max(b as u64);
        }
    }

    fn begin_contig(&mut self, t: i64) {
        self.tid = t;
        self.next = 0;
        self.depth = 0;
        self.pending_end = 0;
        self.waiting.clear();
        self.open = self.plan.regions.partition_point(|r| (r.tid as i64) < t);
        self.contigs[t as usize].hist = vec![0; MAX_DEPTH + 1];
    }

    /// Positions `[next, to)` are final.
    fn advance(&mut self, to: u64) {
        if self.tid < 0 || self.next >= to {
            return;
        }
        let t = self.tid as usize;
        let to = to.min(self.lengths[t]);
        while self.next < to {
            let start = self.next;
            if self.depth == 0 && start >= self.pending_end {
                self.run(t, start, to, 0);
                self.next = to;
                break;
            }
            let slot = (start & MASK) as usize;
            self.depth += std::mem::take(&mut self.ring[slot]) as i64;
            // extend while nothing changes, at most to the end of the ring
            let limit = to.min((start | MASK) + 1);
            let stop = (limit - start) as usize;
            let same = self.ring[slot + 1..slot + stop].iter().position(|&x| x != 0).map_or(stop, |k| k + 1);
            let end = start + same as u64;
            self.run(t, start, end, self.depth.max(0) as u32);
            self.next = end;
        }
    }

    fn run(&mut self, t: usize, start: u64, end: u64, d: u32) {
        let n = end - start;
        let c = &mut self.contigs[t];
        let at = if d as usize > DEEPEST { DEEPEST - 10 } else { d as usize };
        if at >= c.hist.len() {
            c.hist.resize(at + at / 8 + 1, 0);
        }
        c.hist[at] += n;
        c.bases += d as u64 * n;
        c.min = c.min.min(d);
        c.max = c.max.max(d);
        if self.plan.per_base {
            let runs = &mut self.runs[t];
            match runs.last_mut() {
                Some(l) if l.1 as u64 == start && l.2 == d => l.1 = end as u32,
                _ => runs.push((start as u32, end as u32, d)),
            }
        }
        let regions = &self.plan.regions;
        while self.open < regions.len() && regions[self.open].tid == t && regions[self.open].end <= start {
            self.open += 1;
        }
        let mut k = self.open;
        while k < regions.len() && regions[k].tid == t && regions[k].start < end {
            let (a, b) = (regions[k].start.max(start), regions[k].end.min(end));
            if b > a {
                let r = &mut self.regions[k];
                r.bases += (b - a) * d as u64;
                for (x, &th) in r.at_least.iter_mut().zip(&self.plan.thresholds) {
                    *x += (b - a) * (d >= th) as u64;
                }
            }
            k += 1;
        }
    }

    fn finish_contig(&mut self) {
        if self.tid >= 0 && (self.tid as usize) < self.lengths.len() {
            self.advance(self.lengths[self.tid as usize]);
        }
    }

    fn skip_contigs(&mut self, to: i64) {
        for t in (self.tid + 1).max(0)..to.min(self.lengths.len() as i64) {
            self.begin_contig(t);
            self.advance(self.lengths[t as usize]);
        }
    }

    pub fn finish(&mut self) {
        self.finish_at(self.lengths.len());
    }

    pub fn finish_at(&mut self, to: usize) {
        self.finish_contig();
        self.skip_contigs(to as i64);
        self.tid = to as i64;
        self.ring = Vec::new();
        self.waiting = HashMap::default();
    }

    /// Adds a part of the same file that covers other contigs.
    pub fn merge(&mut self, o: Depth) {
        for (a, b) in self.contigs.iter_mut().zip(o.contigs) {
            if !b.hist.is_empty() {
                *a = b;
            }
        }
        for (a, b) in self.regions.iter_mut().zip(o.regions) {
            a.bases += b.bases;
            for (x, y) in a.at_least.iter_mut().zip(b.at_least) {
                *x += y;
            }
        }
        for (a, b) in self.runs.iter_mut().zip(o.runs) {
            if !b.is_empty() {
                *a = b;
            }
        }
        self.overlap_bases += o.overlap_bases;
        self.overlap_not_proper += o.overlap_not_proper;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    fn rec(name: &str, tid: i32, pos: i32, flag: u16, cigar: &[(u32, u32)], mate_pos: i32) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend(tid.to_le_bytes());
        r.extend(pos.to_le_bytes());
        r.push(name.len() as u8 + 1);
        r.push(60);
        r.extend(0u16.to_le_bytes());
        r.extend((cigar.len() as u16).to_le_bytes());
        r.extend(flag.to_le_bytes());
        r.extend(0u32.to_le_bytes());
        r.extend(tid.to_le_bytes());
        r.extend(mate_pos.to_le_bytes());
        r.extend(0i32.to_le_bytes());
        r.extend(name.as_bytes());
        r.push(0);
        for (op, n) in cigar {
            r.extend(((n << 4) | op).to_le_bytes());
        }
        r
    }

    /// More than `MAX_DEPTH` reads on one place, and a pair not flagged as proper.
    #[test]
    fn deep_places_and_pairs_as_in_mosdepth() {
        for (proper_only, both) in [(false, 2501), (true, 2502)] {
            let mut d = Depth::new(vec![1000], Arc::new(Plan { proper_only, ..Default::default() }));
            for i in 0..2500 {
                d.push(&rec(&format!("r{i}"), 0, 100, 0, &[(0, 50)], -1));
            }
            d.push(&rec("pair", 0, 100, 0x41, &[(0, 50)], 110));
            d.push(&rec("pair", 0, 110, 0x81, &[(0, 40)], 100));
            d.finish();
            let c = &d.contigs[0];
            assert_eq!((c.max, c.hist[2501], c.hist.iter().sum::<u64>()), (both, if proper_only { 10 } else { 50 }, 1000));
        }
    }

    /// Random pairs with gaps against a plain array that marks every fragment once.
    #[test]
    fn equals_a_plain_count_per_fragment() {
        let mut x = 88172645463325252u64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let len = 5000usize;
        let mut recs: Vec<(i32, i32, Vec<u8>)> = Vec::new();
        let mut want = vec![vec![0u32; len]; 3];
        for i in 0..1500 {
            let tid = [0, 2][rnd(2) as usize];
            let mut cigar = || match rnd(4) {
                0 => vec![(4, 5), (0, 40 + rnd(60) as u32), (2, 1 + rnd(9) as u32), (0, 30)],
                1 => vec![(0, 20), (1, 3), (0, 50)],
                2 => vec![(0, 10), (2, 2), (0, 10), (2, 2), (0, 10), (2, 2), (0, 10), (2, 2), (0, 10), (2, 3), (0, 9)],
                _ => vec![(0, 100)],
            };
            let (c1, c2) = (cigar(), cigar());
            let p1 = rnd(len as u64 - 20) as i32;
            let p2 = (p1 + rnd(130) as i32).min(len as i32 - 1);
            let mut mark = vec![false; len];
            for (p, c) in [(p1, &c1), (p2, &c2)] {
                let mut at = p as usize;
                for &(op, n) in c.iter() {
                    if op == 0 {
                        mark.iter_mut().skip(at).take(n as usize).for_each(|m| *m = true);
                    }
                    if op == 0 || op == 2 {
                        at += n as usize;
                    }
                }
            }
            for (w, m) in want[tid as usize].iter_mut().zip(mark) {
                *w += m as u32;
            }
            let name = format!("read{i}");
            recs.push((tid, p1, rec(&name, tid, p1, 0x41, &c1, p2)));
            recs.push((tid, p2, rec(&name, tid, p2, 0x81, &c2, p1)));
        }
        recs.push((0, 10, rec("dup", 0, 10, 0x400, &[(0, 100)], -1)));
        recs.sort_by_key(|r| (r.0, r.1));
        let regions = vec![
            Region { tid: 0, start: 0, end: 700, name: None },
            Region { tid: 0, start: 100, end: 4999, name: None },
            Region { tid: 2, start: 4000, end: 9000, name: None },
        ];
        let plan = Arc::new(Plan { regions: regions.clone(), thresholds: vec![1, 20], per_base: true, ..Default::default() });
        let mut d = Depth::new(vec![len as u64; 3], plan.clone());
        for r in &recs {
            d.push(&r.2);
        }
        d.finish();
        for t in 0..3 {
            let mut got = vec![0u32; len];
            for &(a, b, v) in &d.runs[t] {
                got[a as usize..b as usize].fill(v);
            }
            assert_eq!(got, want[t], "contig {t}");
            assert_eq!(d.contigs[t].hist.iter().sum::<u64>(), len as u64);
            assert_eq!(d.contigs[t].max, *want[t].iter().max().unwrap());
            assert!(d.overlap_not_proper == d.overlap_bases && d.overlap_bases > 0);
        }
        for (r, g) in regions.iter().zip(&d.regions) {
            let w = &want[r.tid][r.start as usize..(r.end as usize).min(len)];
            assert_eq!(g.bases, w.iter().map(|&v| v as u64).sum::<u64>());
            assert_eq!(g.at_least[1], w.iter().filter(|&&v| v >= 20).count() as u64);
        }
        // the same from two parts
        let mut a = Depth::new(vec![len as u64; 3], plan.clone());
        let mut b = Depth::new(vec![len as u64; 3], plan);
        b.start_at(1);
        for r in &recs {
            if r.0 == 0 { a.push(&r.2) } else { b.push(&r.2) }
        }
        a.finish_at(1);
        b.finish();
        a.merge(b);
        assert_eq!((a.contigs, a.regions, a.runs), (d.contigs, d.regions, d.runs));
    }
}
