//! Small synthetic BAM files: read pairs over the sites of the built-in table on chr1, chr2 and
//! chr20, with the genotypes of the wanted sample, plus chrX and chrY and unplaced reads at the end.
#![allow(dead_code)]
use gc_io::bam::{Header, Writer};
use qc_wgs::fingerprint::Fingerprint;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

pub const LEN: usize = 50;

/// xorshift, so that every run and every platform has the same data
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

pub struct Dir(pub PathBuf);
impl Dir {
    pub fn new(name: &str) -> Self {
        let d = std::env::temp_dir().join(format!("qcwgs_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    pub fn path(&self, n: &str) -> String {
        self.0.join(n).to_string_lossy().into_owned()
    }
}
impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn run(args: &[&str]) -> Output {
    run_env(args, &[])
}

pub fn run_env(args: &[&str], env: &[(&str, &str)]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_qc-wgs")).args(args).envs(env.iter().copied()).env("QC_WGS_NO_UPDATE", "1").output().unwrap()
}

pub fn ok(o: &Output) {
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

const CONTIGS: [(&str, u32); 5] = [("chr1", 248_956_422), ("chr2", 242_193_529), ("chr20", 64_444_167), ("chrX", 156_040_895), ("chrY", 57_227_415)];

/// alleles (0 = reference, 1 = other) of both haplotypes at every used site
pub type Haplotypes = Vec<[u8; 2]>;

fn sites() -> Fingerprint {
    Fingerprint::builtin(&CONTIGS.iter().map(|c| c.0.to_string()).collect::<Vec<_>>())
}

/// one person drawn from the allele frequencies of a population of the table (1 = amr)
pub fn founder(seed: u64, population: usize) -> Haplotypes {
    let mut r = Rng(seed);
    sites().sites.iter().map(|s| [0; 2].map(|_: u8| (r.unit() < s.pop_af[population]) as u8)).collect()
}

pub fn child(a: &Haplotypes, b: &Haplotypes, seed: u64) -> Haplotypes {
    let mut r = Rng(seed);
    a.iter().zip(b).map(|(x, y)| [x[(r.next() >> 40 & 1) as usize], y[(r.next() >> 40 & 1) as usize]]).collect()
}

fn code(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    }
}

fn record(tid: i32, pos: i32, flag: u16, mate: i32, name: &str, seq: &[u8], qual: u8) -> Vec<u8> {
    let mapped = flag & 4 == 0;
    let mut v = Vec::new();
    v.extend(tid.to_le_bytes());
    v.extend(pos.to_le_bytes());
    v.push(name.len() as u8 + 1);
    v.push(if mapped { 60 } else { 0 });
    let bin = if pos < 0 { 4680 } else { 4681 + (pos as u32 >> 14) as u16 };
    v.extend(bin.to_le_bytes());
    v.extend((mapped as u16).to_le_bytes());
    v.extend(flag.to_le_bytes());
    v.extend((seq.len() as u32).to_le_bytes());
    v.extend(tid.to_le_bytes());
    v.extend(mate.to_le_bytes());
    v.extend((if mate > pos { mate - pos + LEN as i32 } else { pos - mate - LEN as i32 }).to_le_bytes());
    v.extend(name.as_bytes());
    v.push(0);
    if mapped {
        v.extend(((seq.len() as u32) << 4).to_le_bytes());
    }
    v.extend(seq.chunks(2).map(|c| code(c[0]) << 4 | c.get(1).map_or(0, |b| code(*b))));
    v.extend(seq.iter().map(|_| qual));
    v
}

/// Writes PATH and its index. `other` = (haplotypes, share) mixes a second sample in.
pub fn bam(path: &str, sample: &str, hap: &Haplotypes, other: Option<(&Haplotypes, f64)>, pairs: usize, seed: u64) {
    let fp = sites();
    let mut r = Rng(seed);
    let mut recs: Vec<(i32, i32, Vec<u8>)> = Vec::new();
    let mut n = 0;
    let mut add = |tid: usize, at: i64, allele: Option<(i64, u8)>, r: &mut Rng, recs: &mut Vec<(i32, i32, Vec<u8>)>| {
        n += 1;
        let gap = 10 + (r.next() % 60) as i64;
        let mut read = |start: i64| -> Vec<u8> {
            (0..LEN as i64)
                .map(|i| match allele {
                    Some((p, b)) if p == start + i => b,
                    _ => b"ACGT"[(r.next() >> 33) as usize & 3],
                })
                .collect()
        };
        let (s1, s2) = (at, at + gap);
        let (a, b) = (read(s1), read(s2));
        let dup = if n % 10 == 0 { 1024 } else { 0 };
        let name = format!("p{n}");
        recs.push((tid as i32, s1 as i32, record(tid as i32, s1 as i32, 99 | dup, s2 as i32, &name, &a, 35)));
        recs.push((tid as i32, s2 as i32, record(tid as i32, s2 as i32, 147 | dup, s1 as i32, &name, &b, 30)));
    };
    for (k, s) in fp.sites.iter().enumerate() {
        let Some(tid) = CONTIGS.iter().position(|c| c.0 == s.contig) else { continue };
        for _ in 0..pairs {
            let h = match other {
                Some((o, share)) if r.unit() < share => o,
                _ => hap,
            };
            let base = if h[k][(r.next() >> 40 & 1) as usize] == 1 { s.alt } else { s.reference };
            let from = s.pos as i64 - (r.next() % LEN as u64) as i64;
            add(tid, from.max(0), Some((s.pos as i64, base)), &mut r, &mut recs);
        }
    }
    for (tid, count) in [(3, 200), (4, 80)] {
        for _ in 0..count {
            let at = (r.next() % (CONTIGS[tid].1 as u64 - 1000)) as i64;
            add(tid, at, None, &mut r, &mut recs);
        }
    }
    recs.sort_by_key(|x| (x.0, x.1));
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (c, l) in CONTIGS {
        text += &format!("@SQ\tSN:{c}\tLN:{l}\n");
    }
    text += &format!("@RG\tID:1\tSM:{sample}\n");
    let head = Header { text: text.into_bytes(), refs: CONTIGS.iter().map(|(c, l)| (c.to_string(), *l)).collect() };
    let mut w = Writer::create(path, &head, 2).unwrap();
    for (_, _, x) in &recs {
        w.write_record(x).unwrap();
    }
    for i in 0..40 {
        w.write_record(&record(-1, -1, 4, -1, &format!("u{i}"), b"TTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTT", 33)).unwrap();
    }
    w.finish().unwrap();
    index(path);
}

pub fn index(path: &str) {
    let i = gc_io::bam::build_index(path, 0, 2).unwrap();
    i.write(std::fs::File::create(format!("{path}.bai")).unwrap()).unwrap();
}

pub fn json(path: &str) -> serde_json::Value {
    serde_json::from_slice(&std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"))).unwrap()
}

pub fn exists(p: &str) -> bool {
    Path::new(p).exists()
}
