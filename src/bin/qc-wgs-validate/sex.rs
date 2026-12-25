//! Sex chromosomes of the people of the 1000 Genomes Project against the pedigree, from the indexes
//! of their files (tools/fetch_indexes.py): an index tells how many reads lie where.
use crate::Res;
use qc_wgs::qc::BIN;
use qc_wgs::sex;
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::io::Read;
use std::path::Path;

/// Bins of chromosome 1 to 22, X and Y.
type Bins = Vec<Vec<u64>>;

/// Lines of a CRAI: contig, start, span, ...; every slice holds the same number of reads.
fn crai(data: &[u8]) -> Res<Bins> {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(data).read_to_string(&mut text).map_err(|e| e.to_string())?;
    let mut bins = vec![Vec::new(); 24];
    for l in text.lines() {
        let c: Vec<i64> = l.split('\t').take(3).map(|x| x.parse().unwrap_or(-1)).collect();
        let [contig @ 0..24, start, span] = c[..] else { continue };
        if start < 1 || span < 1 {
            continue;
        }
        let (from, to) = (start as u64 - 1, (start + span) as u64 - 1);
        let b: &mut Vec<u64> = &mut bins[contig as usize];
        b.resize(b.len().max(to.div_ceil(BIN) as usize), 0);
        for i in from / BIN..to.div_ceil(BIN) {
            let here = to.min((i + 1) * BIN) - from.max(i * BIN);
            b[i as usize] += 1_000_000 * here / span as u64;
        }
    }
    Ok(bins)
}

/// The linear index of a BAI: place in the file for every 16,384 positions. The compressed bytes
/// between two places stand for the reads.
fn bai(data: &[u8]) -> Res<Bins> {
    let mut at = 8;
    let mut take = |n: usize| -> Res<&[u8]> {
        at += n;
        data.get(at - n..at).ok_or_else(|| "BAI ends early".to_string())
    };
    let int = |b: &[u8]| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize;
    let mut bins = Vec::new();
    for _ in 0..24 {
        for _ in 0..int(take(4)?) {
            let chunks = int(&take(8)?[4..]);
            take(16 * chunks)?;
        }
        let n = int(take(4)?);
        let mut places: Vec<u64> = take(8 * n)?.as_chunks::<8>().0.iter().map(|b| u64::from_le_bytes(*b) >> 16).collect();
        // windows before the first read hold 0
        let first = places.iter().copied().find(|p| *p > 0).unwrap_or(0);
        places.iter_mut().take_while(|p| **p == 0).for_each(|p| *p = first);
        let place = |pos: u64| {
            let (i, part) = ((pos >> 14) as usize, (pos & 16_383) as f64 / 16_384.0);
            let get = |i: usize| places[i.min(n - 1)] as f64;
            get(i) + part * (get(i + 1) - get(i))
        };
        let count = if n == 0 { 0 } else { ((n as u64) << 14).div_ceil(BIN) };
        bins.push((0..count).map(|i| (place((i + 1) * BIN) - place(i * BIN)).max(0.0) as u64).collect());
    }
    Ok(bins)
}

pub fn run(dir: &str, pedigree: &str, out: &str) -> Res<()> {
    let text = crate::read(Path::new(pedigree))?;
    let sex_of: HashMap<&str, &str> = text.lines().skip(1).filter_map(|l| {
        let c: Vec<&str> = l.split_whitespace().collect();
        Some((*c.get(1)?, match *c.get(4)? { "1" => "XY", "2" => "XX", _ => return None }))
    }).collect();
    let mut all = String::from("genome\tsample\tpedigree\tx\ty\tcall\tmean_x\tmean_y\tcall_by_mean\n");
    let mut sum: BTreeMap<(&str, &str), [u64; 6]> = BTreeMap::new();
    for genome in ["grch37", "grch38"] {
        let folder = Path::new(dir).join(genome);
        let mut files: Vec<_> = std::fs::read_dir(&folder).map_err(|e| format!("{}: {e}", folder.display()))?.flatten().map(|e| e.path()).collect();
        files.retain(|p| p.extension().is_some_and(|e| e == "crai" || e == "bai"));
        files.sort();
        let found = crate::parallel(files.len(), |i| -> Res<_> {
            let data = std::fs::read(&files[i]).map_err(|e| e.to_string())?;
            let bins = if files[i].extension().is_some_and(|e| e == "crai") { crai(&data) } else { bai(&data) };
            let bins = bins.map_err(|e| format!("{}: {e}", files[i].display()))?;
            let mean = |b: &[Vec<u64>]| b.iter().flatten().sum::<u64>() as f64 / b.iter().map(Vec::len).sum::<usize>().max(1) as f64;
            let auto = mean(&bins[..22]);
            Ok((sex::ratios(bins[..22].iter().map(|b| &b[..]), &bins[22], &bins[23]), mean(&bins[22..23]) / auto, mean(&bins[23..]) / auto))
        });
        for (file, r) in files.iter().zip(found) {
            let name = file.file_stem().unwrap_or_default().to_string_lossy();
            let Some(&truth) = sex_of.get(&*name) else { continue };
            let (r, mean_x, mean_y) = r?;
            let before = sex::call_by_mean(mean_x, mean_y);
            let call = r.map_or("unbekannt", sex::call);
            let (x, y) = r.map_or((f64::NAN, f64::NAN), |r| (r.x, r.y));
            let _ = writeln!(all, "{genome}\t{name}\t{truth}\t{x:.3}\t{y:.3}\t{call}\t{mean_x:.3}\t{mean_y:.3}\t{before}");
            let s = sum.entry((genome, truth)).or_default();
            for (at, call) in [(0, call), (3, before)] {
                s[at + if call == truth { 0 } else if matches!(call, "XX" | "XY") { 1 } else { 2 }] += 1;
            }
        }
    }
    let mut table = String::from("genome\tpedigree\tpeople\tsame\tother\tunclear\tsame_by_mean\tother_by_mean\tunclear_by_mean\n");
    for ((genome, truth), [same, other, unclear, a, b, c]) in &sum {
        let _ = writeln!(table, "{genome}\t{truth}\t{}\t{same}\t{other}\t{unclear}\t{a}\t{b}\t{c}", same + other + unclear);
    }
    print!("{table}");
    let out = Path::new(out);
    for (name, text) in [("sex.tsv", table), ("sex_all.tsv", all)] {
        std::fs::write(out.join(name), text).map_err(|e| e.to_string())?;
    }
    Ok(())
}
