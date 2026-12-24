//! Reads the input once and counts everything.
//!
//! A BAM with an index is cut at contig borders; every part is counted on its own thread and the
//! parts are added up. All results are sums, so they do not depend on the number of threads. A BAM
//! without a (fitting) index and a CRAM are read from start to end while several threads count.

use crate::depth::{Depth, Plan};
use crate::fingerprint::{Build, Fingerprint};
use crate::{BamQc, ReadCounter, ReadQc};
use gc_io::{bam, bgzf, cram};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};

/// Error code of `crate::errors` and message.
pub type Failure = (&'static str, String);

#[derive(Debug, Clone, Default)]
pub struct Options {
    pub threads: usize,
    pub reference: Option<PathBuf>,
    /// regions by contig name; resolved against the header
    pub by: Option<By>,
    pub thresholds: Vec<u32>,
    pub per_base: bool,
    pub min_mapq: u8,
    /// false: always read from start to end
    pub parts: bool,
    /// false: leave the module out
    pub read_quality: bool,
    pub fingerprint: bool,
}

/// `--by`: windows of a fixed size or a BED file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum By {
    Window(u64),
    Bed(PathBuf),
}

/// Everything counted in one file.
pub struct Scan {
    pub header_text: String,
    pub build: Option<Build>,
    pub qc: BamQc,
    pub depth: Depth,
    /// how the file was read: parts counted side by side, 1 = from start to end
    pub parts: usize,
    /// why the index was not used
    pub note: Option<String>,
}

/// Bytes of the input read so far, for the progress display.
#[derive(Default)]
pub struct Progress {
    pub done: AtomicU64,
    pub total: AtomicU64,
}

struct Counting<R> {
    inner: R,
    progress: Arc<Progress>,
}

impl<R: Read> Read for Counting<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.progress.done.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

impl<R: std::io::Seek> std::io::Seek for Counting<R> {
    fn seek(&mut self, p: std::io::SeekFrom) -> std::io::Result<u64> {
        self.inner.seek(p)
    }
}

fn damaged(path: &Path, e: impl std::fmt::Display) -> Failure {
    ("QC-E014", format!("{}: {e}", path.display()))
}

/// What all parts share.
struct Setup {
    contigs: Vec<(String, u64)>,
    plan: Arc<Plan>,
    fingerprint: Option<Fingerprint>,
    read_quality: bool,
}

impl Setup {
    fn new(contigs: Vec<(String, u64)>, opt: &Options) -> Result<(Self, Option<Build>), Failure> {
        let build = Build::detect(&contigs);
        let mut plan = Plan {
            regions: match &opt.by {
                Some(by) => regions(by, &contigs)?,
                None => Vec::new(),
            },
            thresholds: opt.thresholds.clone(),
            per_base: opt.per_base,
            min_mapq: opt.min_mapq,
            proper_only: std::env::var("QC_WGS_OVERLAP").is_ok_and(|v| v == "proper"),
        };
        plan.regions.sort_by_key(|r| (r.tid, r.start, r.end));
        let names: Vec<String> = contigs.iter().map(|c| c.0.clone()).collect();
        let fingerprint = build.filter(|_| opt.fingerprint).map(|b| Fingerprint::builtin_for(&names, b));
        Ok((Setup { contigs, plan: Arc::new(plan), fingerprint, read_quality: opt.read_quality }, build))
    }

    fn qc(&self) -> BamQc {
        BamQc::new(self.contigs.clone())
    }

    fn depth(&self) -> Depth {
        Depth::new(self.contigs.iter().map(|c| c.1).collect(), self.plan.clone())
    }
}

fn regions(by: &By, contigs: &[(String, u64)]) -> Result<Vec<crate::depth::Region>, Failure> {
    use crate::depth::Region;
    let mut out = Vec::new();
    match by {
        By::Window(w) => {
            for (tid, (_, len)) in contigs.iter().enumerate() {
                let mut start = 0;
                while start < *len {
                    let end = (start + w).min(*len);
                    out.push(Region { tid, start, end, name: None });
                    start = end;
                }
            }
        }
        By::Bed(p) => {
            let wrong = |m: String| ("QC-E016", format!("{}: {m}", p.display()));
            let text = std::fs::read(p).map_err(|e| ("QC-E010", format!("{}: {e}", p.display())))?;
            let mut raw = String::new();
            if text.starts_with(&[0x1f, 0x8b]) {
                flate2::read::MultiGzDecoder::new(&text[..]).read_to_string(&mut raw).map_err(|e| wrong(e.to_string()))?;
            } else {
                raw = String::from_utf8(text).map_err(|e| wrong(e.to_string()))?;
            }
            let ids: std::collections::HashMap<&str, usize> = contigs.iter().enumerate().map(|(i, c)| (c.0.as_str(), i)).collect();
            for (n, l) in raw.lines().enumerate() {
                if l.is_empty() || l.starts_with('#') || l.starts_with("track") || l.starts_with("browser") {
                    continue;
                }
                let c: Vec<&str> = l.split('\t').collect();
                let span = (c.get(1).and_then(|x| x.trim().parse::<u64>().ok()), c.get(2).and_then(|x| x.trim().parse::<u64>().ok()));
                let (Some(start), Some(end)) = span else {
                    return Err(wrong(format!("line {} is not BED: {l}", n + 1)));
                };
                // chromosomes the file does not have are left out, as mosdepth does
                let Some(&tid) = ids.get(c[0]) else { continue };
                let end = end.min(contigs[tid].1);
                if start < end {
                    out.push(Region { tid, start, end, name: c.get(3).map(|s| s.trim().to_string()) });
                }
            }
            if out.is_empty() {
                return Err(wrong("no region lies on a chromosome of the input".into()));
            }
        }
    }
    Ok(out)
}

/// One part of a BAM: contigs `from..to`, records from `start` on.
struct Part {
    from: usize,
    to: usize,
    start: u64,
    /// where the next part begins; the last part runs to the end of the file
    stop: Option<u64>,
}

fn find_index(path: &Path) -> Option<PathBuf> {
    let s = path.to_string_lossy();
    [format!("{s}.bai"), format!("{}.bai", s.trim_end_matches(".bam")), format!("{s}.csi")]
        .iter()
        .map(PathBuf::from)
        .find(|p| p.exists())
}

/// Cuts the file at contig borders; neighbouring small contigs stay together.
fn cut(index: &gc_io::index::Index, contigs: &[(String, u64)], size: u64) -> Vec<Part> {
    let mut starts: Vec<(usize, u64)> = (0..contigs.len().min(index.refs.len()))
        .filter_map(|t| Some((t, index.query(t, 0, contigs[t].1.max(1) as i64).iter().map(|c| c.beg).min()?)))
        .collect();
    if starts.windows(2).any(|w| w[0].1 > w[1].1) {
        starts.clear();
    }
    let least = size / 200;
    let mut parts: Vec<Part> = Vec::new();
    for (t, start) in starts {
        match parts.last() {
            Some(p) if (start >> 16) - (p.start >> 16) < least => {}
            _ => parts.push(Part { from: t, to: contigs.len(), start, stop: None }),
        }
    }
    for i in 1..parts.len() {
        parts[i - 1].to = parts[i].from;
        parts[i - 1].stop = Some(parts[i].start);
    }
    if let Some(p) = parts.first_mut() {
        p.from = 0;
    }
    parts
}

/// Reads one record into `out`; false at the end of the file.
fn next_record<R: Read>(r: &mut R, out: &mut Vec<u8>) -> std::io::Result<bool> {
    let mut b = [0u8; 4];
    let mut got = 0;
    while got < 4 {
        match r.read(&mut b[got..])? {
            0 if got == 0 => return Ok(false),
            0 => return Err(std::io::Error::other("record truncated")),
            n => got += n,
        }
    }
    let n = i32::from_le_bytes(b);
    if !(32..1 << 28).contains(&n) {
        return Err(std::io::Error::other(format!("record length {n} invalid")));
    }
    out.resize(n as usize, 0);
    r.read_exact(out)?;
    Ok(true)
}

enum PartError {
    /// the index does not fit the file: read it from start to end instead
    Index(String),
    Failure(Failure),
}

fn count_part(path: &Path, part: &Part, setup: &Setup, reads: &mut ReadCounter, progress: &Arc<Progress>) -> Result<(BamQc, Depth), PartError> {
    let fail = |e: std::io::Error| PartError::Failure(damaged(path, e));
    let file = Counting { inner: File::open(path).map_err(fail)?, progress: progress.clone() };
    let mut r = bgzf::Reader::new(BufReader::with_capacity(1 << 20, file));
    r.seek_virtual(part.start).map_err(fail)?;
    let mut qc = setup.qc();
    let mut depth = setup.depth();
    qc.start_at(part.from);
    depth.start_at(part.from);
    qc.fingerprint = setup.fingerprint.clone().map(Box::new);
    let mut rec = Vec::with_capacity(1024);
    loop {
        let at = r.virtual_position();
        if part.stop.is_some_and(|s| at >= s) {
            if part.stop != Some(at) {
                return Err(PartError::Index("a part does not end where the next one starts".into()));
            }
            break;
        }
        if !next_record(&mut r, &mut rec).map_err(fail)? {
            if part.stop.is_some() {
                return Err(PartError::Index("the file ends before the index says".into()));
            }
            break;
        }
        let tid = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        if tid >= 0 && !(part.from..part.to).contains(&(tid as usize)) {
            return Err(PartError::Index("a record lies on another contig than the index says".into()));
        }
        qc.push(&rec).map_err(|e| PartError::Failure(unsorted(path, &e)))?;
        depth.push(&rec);
        if setup.read_quality {
            reads.add_record(&rec);
        }
    }
    qc.finish_at(part.to);
    depth.finish_at(part.to);
    Ok((qc, depth))
}

fn unsorted(path: &Path, e: &crate::qc::NotSorted) -> Failure {
    ("QC-E018", format!("{}: record on contig {} at {} comes too late", path.display(), e.tid, e.pos))
}

/// Counts a BAM sorted by position.
pub fn bam(path: &Path, opt: &Options, progress: &Arc<Progress>) -> Result<Scan, Failure> {
    let threads = opt.threads.max(1);
    let size = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    progress.total.store(size, Ordering::Relaxed);
    let head = bam::Reader::open(path, 1).map_err(|e| damaged(path, e))?.header;
    let contigs: Vec<(String, u64)> = head.refs.iter().map(|(n, l)| (n.clone(), *l as u64)).collect();
    let (setup, build) = Setup::new(contigs, opt)?;
    let header_text = String::from_utf8_lossy(&head.text).trim_end_matches('\0').to_string();
    let mut note = None;
    if opt.parts && threads > 1 {
        let index = match find_index(path) {
            None => Err("no index next to the file".to_string()),
            Some(p) => File::open(&p).and_then(gc_io::index::Index::read).map_err(|e| format!("{}: {e}", p.display())),
        };
        let parts = index.map(|i| cut(&i, &setup.contigs, size));
        match parts {
            Ok(parts) if parts.len() > 1 => match in_parts(path, &parts, &setup, threads, progress) {
                Ok((qc, depth)) => return Ok(Scan { header_text, build, qc, depth, parts: parts.len(), note: None }),
                // damage may come from an index of another file that points into the middle of a
                // block; reading from the start tells whether the file itself is damaged
                Err(PartError::Failure(("QC-E014", why))) => note = Some(format!("a part could not be read: {why}")),
                Err(PartError::Failure(f)) => return Err(f),
                Err(PartError::Index(why)) => note = Some(why),
            },
            Ok(_) => note = Some("the index has no contig borders to cut at".into()),
            Err(why) => note = Some(why),
        }
    }
    progress.done.store(0, Ordering::Relaxed);
    let file = Counting { inner: File::open(path).map_err(|e| damaged(path, e))?, progress: progress.clone() };
    let mut r = bam::Reader::new(BufReader::with_capacity(1 << 20, file), threads).map_err(|e| damaged(path, e))?;
    let mut rec = Vec::new();
    let (qc, depth) = stream(path, &setup, threads, || {
        let mut batch: Vec<u8> = Vec::with_capacity(BATCH + 4096);
        while batch.len() < BATCH {
            if !r.read_record(&mut rec).map_err(|e| damaged(path, e))? {
                break;
            }
            batch.extend_from_slice(&(rec.len() as u32).to_le_bytes());
            batch.extend_from_slice(&rec);
        }
        Ok((!batch.is_empty()).then_some(batch))
    })?;
    Ok(Scan { header_text, build, qc, depth, parts: 1, note })
}

/// Counts a CRAM sorted by position.
pub fn cram(path: &Path, opt: &Options, progress: &Arc<Progress>) -> Result<Scan, Failure> {
    let threads = opt.threads.max(1);
    let missing = |e: std::io::Error| {
        let m = e.to_string();
        // GCIO-R002/R003: the reference is missing or does not fit
        if opt.reference.is_none() && !m.contains("GCIO-R001") {
            ("QC-E017", format!("{}: {m}", path.display()))
        } else {
            damaged(path, m)
        }
    };
    let mut r = cram::MtReader::open(path, opt.reference.as_deref(), threads, None).map_err(missing)?;
    let head = r.header().clone();
    let contigs: Vec<(String, u64)> = head.refs.iter().map(|(n, l)| (n.clone(), *l as u64)).collect();
    let (setup, build) = Setup::new(contigs, opt)?;
    let header_text = String::from_utf8_lossy(&head.text).trim_end_matches('\0').to_string();
    // progress in bases of the reference, since a CRAM does not tell where in the file it reads
    let before: Vec<u64> = head.refs.iter().scan(0, |sum, r| Some(std::mem::replace(sum, *sum + r.1 as u64))).collect();
    let all: u64 = head.refs.iter().map(|r| r.1 as u64).sum();
    progress.total.store(all, Ordering::Relaxed);
    let (qc, depth) = stream(path, &setup, threads, || {
        loop {
            match r.next_batch().map_err(missing)? {
                Some((b, _)) if b.is_empty() => continue,
                Some((b, _)) => {
                    let place = b.get(4..12).map(|x| (i32::from_le_bytes([x[0], x[1], x[2], x[3]]), i32::from_le_bytes([x[4], x[5], x[6], x[7]])));
                    let done = place.map_or(0, |(tid, pos)| before.get(tid as usize).map_or(all, |b| b + pos.max(0) as u64));
                    progress.done.store(done, Ordering::Relaxed);
                    return Ok(Some(b));
                }
                None => return Ok(None),
            }
        }
    })?;
    Ok(Scan { header_text, build, qc, depth, parts: 1, note: None })
}

const BATCH: usize = 1 << 21;

fn in_parts(path: &Path, parts: &[Part], setup: &Setup, threads: usize, progress: &Arc<Progress>) -> Result<(BamQc, Depth), PartError> {
    let mut order: Vec<usize> = (0..parts.len()).collect();
    let end = progress.total.load(Ordering::Relaxed);
    order.sort_by_key(|&i| std::cmp::Reverse(parts[i].stop.map_or(end, |s| s >> 16).saturating_sub(parts[i].start >> 16)));
    let next = AtomicUsize::new(0);
    let total: Mutex<Option<(BamQc, Depth)>> = Mutex::new(None);
    let read_total: Mutex<Option<ReadQc>> = Mutex::new(None);
    let failed: Mutex<Option<PartError>> = Mutex::new(None);
    std::thread::scope(|s| {
        for _ in 0..threads.min(parts.len()) {
            s.spawn(|| {
                // one for all parts of the thread: its tables are large
                let mut reads = ReadCounter::default();
                loop {
                    let k = next.fetch_add(1, Ordering::Relaxed);
                    if k >= order.len() || failed.lock().unwrap().is_some() {
                        let (r, mut all) = (reads.finish(), read_total.lock().unwrap());
                        match all.as_mut() {
                            Some(t) => t.merge(&r),
                            None => *all = Some(r),
                        }
                        return;
                    }
                    match count_part(path, &parts[order[k]], setup, &mut reads, progress) {
                        Ok((q, d)) => {
                            let mut t = total.lock().unwrap();
                            match t.as_mut() {
                                Some((qc, depth)) => {
                                    qc.merge(&q);
                                    depth.merge(d);
                                }
                                None => *t = Some((q, d)),
                            }
                        }
                        Err(e) => {
                            failed.lock().unwrap().get_or_insert(e);
                            return;
                        }
                    }
                }
            });
        }
    });
    if let Some(e) = failed.into_inner().unwrap() {
        return Err(e);
    }
    let (mut qc, depth) = total.into_inner().unwrap().ok_or(PartError::Index("no part".into()))?;
    qc.reads = read_total.into_inner().unwrap().filter(|_| setup.read_quality).map(Box::new);
    Ok((qc, depth))
}

/// Records of a batch (each with its length field).
fn records(batch: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut at = 0;
    std::iter::from_fn(move || {
        let n = u32::from_le_bytes(batch.get(at..at + 4)?.try_into().ok()?) as usize;
        let r = batch.get(at + 4..at + 4 + n)?;
        at += 4 + n;
        Some(r)
    })
}

/// Counts batches that arrive in file order: one thread for the numbers per record, one for the
/// coverage per fragment and the fingerprint, the others for the read quality (any order).
fn stream(path: &Path, setup: &Setup, threads: usize, mut next: impl FnMut() -> Result<Option<Vec<u8>>, Failure>) -> Result<(BamQc, Depth), Failure> {
    std::thread::scope(|s| {
        let (qc_tx, qc_rx) = sync_channel::<Arc<Vec<u8>>>(8);
        let (depth_tx, depth_rx) = sync_channel::<Arc<Vec<u8>>>(8);
        let (read_tx, read_rx) = sync_channel::<Arc<Vec<u8>>>(8);
        let read_rx = Arc::new(Mutex::new(read_rx));
        let qc = s.spawn(move || {
            let mut qc = setup.qc();
            for b in qc_rx {
                for r in records(&b) {
                    qc.push(r)?;
                }
            }
            qc.finish();
            Ok(qc)
        });
        let depth = s.spawn(move || {
            let mut d = setup.depth();
            let mut f = setup.fingerprint.clone();
            for b in depth_rx {
                for r in records(&b) {
                    d.push(r);
                    if let Some(f) = f.as_mut() {
                        f.push(r);
                    }
                }
            }
            d.finish();
            (d, f)
        });
        let readers: Vec<_> = (0..if setup.read_quality { threads.clamp(1, 8) } else { 0 })
            .map(|_| {
                let read_rx = read_rx.clone();
                s.spawn(move || {
                    let mut q = ReadCounter::default();
                    loop {
                        let b = read_rx.lock().unwrap().recv();
                        let Ok(b) = b else { return q.finish() };
                        for r in records(&b) {
                            q.add_record(r);
                        }
                    }
                })
            })
            .collect();
        let mut result = Ok(());
        loop {
            match next() {
                Ok(Some(b)) => {
                    let b = Arc::new(b);
                    if setup.read_quality {
                        let _ = read_tx.send(b.clone());
                    }
                    let _ = depth_tx.send(b.clone());
                    // the counting thread only stops early when the file is not sorted
                    if qc_tx.send(b).is_err() {
                        break;
                    }
                }
                Ok(None) => break,
                Err(e) => {
                    result = Err(e);
                    break;
                }
            }
        }
        drop((qc_tx, depth_tx, read_tx, read_rx));
        let qc: Result<BamQc, crate::qc::NotSorted> = qc.join().unwrap();
        let (depth, fingerprint) = depth.join().unwrap();
        let mut reads: Option<ReadQc> = None;
        for r in readers {
            let q = r.join().unwrap();
            match reads.as_mut() {
                Some(t) => t.merge(&q),
                None => reads = Some(q),
            }
        }
        result?;
        let mut qc = qc.map_err(|e| unsorted(path, &e))?;
        qc.reads = reads.map(Box::new);
        qc.fingerprint = fingerprint.map(Box::new);
        Ok((qc, depth))
    })
}

/// Opens a FASTQ: plain, gzip or BGZF (several threads).
fn open_fastq(path: &Path, threads: usize, progress: &Arc<Progress>) -> Result<Box<dyn BufRead + Send>, Failure> {
    let fail = |e: std::io::Error| damaged(path, e);
    let mut head = [0u8; 18];
    let mut f = File::open(path).map_err(fail)?;
    let mut n = 0;
    while n < head.len() {
        match f.read(&mut head[n..]).map_err(fail)? {
            0 => break,
            k => n += k,
        }
    }
    let file = Counting { inner: File::open(path).map_err(fail)?, progress: progress.clone() };
    let file = BufReader::with_capacity(1 << 20, file);
    Ok(if head[..2] != [0x1f, 0x8b] {
        Box::new(file)
    } else if n == 18 && head[3] & 4 != 0 && &head[12..14] == b"BC" {
        Box::new(BufReader::with_capacity(1 << 20, bgzf::MtReader::new(file, threads)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(file)))
    })
}

/// Reads of a FASTQ batch: sequences and qualities one after the other, and their ends.
#[derive(Default)]
struct FastqBatch {
    seq: Vec<u8>,
    qual: Vec<u8>,
    names: Vec<u8>,
    /// ends in `seq` (and `qual`) and in `names`
    ends: Vec<(usize, usize)>,
}

/// The name as it stands in a BAM: up to the first blank and without /1 or /2.
fn read_name(line: &[u8]) -> &[u8] {
    let name = line.split(|b| b.is_ascii_whitespace()).next().unwrap_or(&[]);
    name.strip_suffix(b"/1").or(name.strip_suffix(b"/2")).unwrap_or(name)
}

fn fastq_batch(r: &mut dyn BufRead, line: &mut Vec<u8>, seen: &mut u64, path: &Path) -> Result<Option<FastqBatch>, Failure> {
    let wrong = |n: u64, m: &str| ("QC-E016", format!("{}: read {n}: {m}", path.display()));
    let mut b = FastqBatch::default();
    let read = |r: &mut dyn BufRead, line: &mut Vec<u8>| -> Result<bool, Failure> {
        line.clear();
        let n = r.read_until(b'\n', line).map_err(|e| damaged(path, e))?;
        while line.last().is_some_and(|c| *c == b'\n' || *c == b'\r') {
            line.pop();
        }
        Ok(n > 0)
    };
    while b.ends.len() < 8192 {
        if !read(r, line)? {
            break;
        }
        let n = *seen + 1;
        if line.first() != Some(&b'@') {
            if line.is_empty() && !read(r, line)? {
                break;
            }
            return Err(wrong(n, "the name line does not start with @"));
        }
        b.names.extend_from_slice(read_name(&line[1..]));
        if !read(r, line)? {
            return Err(wrong(n, "the file ends in the middle of a read"));
        }
        b.seq.extend_from_slice(line);
        if !read(r, line)? || line.first() != Some(&b'+') {
            return Err(wrong(n, "the third line does not start with +"));
        }
        if !read(r, line)? {
            return Err(wrong(n, "the file ends in the middle of a read"));
        }
        b.qual.extend_from_slice(line);
        if b.qual.len() != b.seq.len() {
            return Err(wrong(n, "sequence and quality differ in length"));
        }
        b.ends.push((b.seq.len(), b.names.len()));
        *seen = n;
    }
    Ok((!b.ends.is_empty()).then_some(b))
}

/// Read quality of one or two FASTQ files. Both files must hold the same number of reads.
pub fn fastq(paths: &[PathBuf], opt: &Options, progress: &Arc<Progress>) -> Result<ReadQc, Failure> {
    let size: u64 = paths.iter().filter_map(|p| std::fs::metadata(p).ok()).map(|m| m.len()).sum();
    progress.total.store(size, Ordering::Relaxed);
    let threads = opt.threads.max(1);
    std::thread::scope(|s| {
        let (tx, rx) = sync_channel::<(usize, FastqBatch)>(2 * threads);
        let rx = Arc::new(Mutex::new(rx));
        let readers: Vec<_> = paths
            .iter()
            .enumerate()
            .map(|(mate, path)| {
                let tx = tx.clone();
                s.spawn(move || -> Result<u64, Failure> {
                    let mut r = open_fastq(path, threads.div_ceil(2), progress)?;
                    let (mut line, mut seen) = (Vec::new(), 0u64);
                    while let Some(b) = fastq_batch(r.as_mut(), &mut line, &mut seen, path)? {
                        if tx.send((mate, b)).is_err() {
                            break;
                        }
                    }
                    Ok(seen)
                })
            })
            .collect();
        drop(tx);
        let counters: Vec<_> = (0..threads)
            .map(|_| {
                let rx = rx.clone();
                s.spawn(move || {
                    let mut q = ReadCounter::default();
                    loop {
                        let b = rx.lock().unwrap().recv();
                        let Ok((mate, b)) = b else { return q.finish() };
                        let mut from = (0, 0);
                        for &end in &b.ends {
                            q.add_named(mate, &b.names[from.1..end.1], &b.seq[from.0..end.0], &b.qual[from.0..end.0]);
                            from = end;
                        }
                    }
                })
            })
            .collect();
        drop(rx);
        let counts: Vec<Result<u64, Failure>> = readers.into_iter().map(|r| r.join().unwrap()).collect();
        let mut total = ReadQc::default();
        for c in counters {
            total.merge(&c.join().unwrap());
        }
        let counts = counts.into_iter().collect::<Result<Vec<u64>, Failure>>()?;
        if counts.len() == 2 && counts[0] != counts[1] {
            return Err(("QC-E016", format!("{} has {} reads, {} has {}", paths[0].display(), counts[0], paths[1].display(), counts[1])));
        }
        Ok(total)
    })
}
