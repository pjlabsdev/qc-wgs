//! The coverage in the files of mosdepth, so that programs that read mosdepth keep working:
//! `PREFIX.mosdepth.global.dist.txt`, `.mosdepth.summary.txt` and, with regions,
//! `.mosdepth.region.dist.txt`, `.regions.bed.gz`, `.thresholds.bed.gz`, with `--per-base`
//! `.per-base.bed.gz`. Contigs without any record are left out, as mosdepth does.

use crate::depth::Depth;
use std::io::{self, BufWriter, Write};

/// One contig of a `.dist.txt`: share of positions with at least each depth, from the largest down.
fn dist(out: &mut impl Write, name: &str, hist: &[u64]) -> io::Result<()> {
    let sum: u64 = hist.iter().sum();
    if sum == 0 {
        return Ok(());
    }
    let last = hist.iter().rposition(|&n| n > 0).unwrap_or(0);
    let mut seen = 0.0;
    for d in (0..=last).rev() {
        if d > 300 && hist[d] == 0 {
            continue;
        }
        seen += hist[d] as f64 / sum as f64;
        if seen < 8e-5 {
            continue;
        }
        writeln!(out, "{name}\t{d}\t{seen:.2}")?;
    }
    Ok(())
}

fn add(total: &mut Vec<u64>, h: &[u64]) {
    total.resize(total.len().max(h.len()), 0);
    for (a, b) in total.iter_mut().zip(h) {
        *a += b;
    }
}

fn file(prefix: &str, end: &str) -> io::Result<BufWriter<std::fs::File>> {
    Ok(BufWriter::new(std::fs::File::create(format!("{prefix}.{end}"))?))
}

/// Writes all files and returns their names' ends.
pub fn write(prefix: &str, names: &[String], d: &Depth, threads: usize) -> io::Result<Vec<String>> {
    let mut made = Vec::new();
    let regions = &d.plan.regions;

    let mut out = file(prefix, "mosdepth.global.dist.txt")?;
    let mut total = Vec::new();
    for (n, c) in names.iter().zip(&d.contigs).filter(|(_, c)| c.seen) {
        dist(&mut out, n, &c.hist)?;
        add(&mut total, &c.hist);
    }
    dist(&mut out, "total", &total)?;
    out.flush()?;
    made.push("mosdepth.global.dist.txt".into());

    let mut out = file(prefix, "mosdepth.summary.txt")?;
    writeln!(out, "chrom\tlength\tbases\tmean\tmin\tmax")?;
    let line = |out: &mut BufWriter<std::fs::File>, n: &str, len: u64, bases: u64, min: u32, max: u32| {
        writeln!(out, "{n}\t{len}\t{bases}\t{:.2}\t{min}\t{max}", bases as f64 / len.max(1) as f64)
    };
    let (mut len, mut bases, mut min, mut max) = (0, 0, u32::MAX, 0);
    let (mut rlen, mut rbases) = (0u64, 0u64);
    for (t, (n, c)) in names.iter().zip(&d.contigs).enumerate() {
        if !c.seen {
            continue;
        }
        line(&mut out, n, c.length, c.bases, c.min, c.max)?;
        len += c.length;
        bases += c.bases;
        min = min.min(c.min);
        max = max.max(c.max);
        let from = regions.partition_point(|r| r.tid < t);
        let to = regions.partition_point(|r| r.tid <= t);
        if to > from {
            let l: u64 = regions[from..to].iter().map(|r| r.end - r.start).sum();
            let b: u64 = d.regions[from..to].iter().map(|r| r.bases).sum();
            writeln!(out, "{n}_region\t{l}\t{b}\t{:.2}\t.\t.", b as f64 / l.max(1) as f64)?;
            rlen += l;
            rbases += b;
        }
    }
    if len > 0 {
        line(&mut out, "total", len, bases, min, max)?;
        if rlen > 0 {
            writeln!(out, "total_region\t{rlen}\t{rbases}\t{:.2}\t.\t.", rbases as f64 / rlen as f64)?;
        }
    }
    out.flush()?;
    made.push("mosdepth.summary.txt".into());

    if !regions.is_empty() {
        // regions by their mean depth, one distribution per contig
        let mut out = file(prefix, "mosdepth.region.dist.txt")?;
        let mut total = Vec::new();
        for (t, n) in names.iter().enumerate() {
            let from = regions.partition_point(|r| r.tid < t);
            let to = regions.partition_point(|r| r.tid <= t);
            let mut h: Vec<u64> = Vec::new();
            for (r, x) in regions[from..to].iter().zip(&d.regions[from..to]) {
                let mean = (x.bases as f64 / (r.end - r.start) as f64 + 0.5) as usize;
                if h.len() <= mean {
                    h.resize(mean + 1, 0);
                }
                h[mean] += 1;
            }
            dist(&mut out, n, &h)?;
            add(&mut total, &h);
        }
        dist(&mut out, "total", &total)?;
        out.flush()?;
        made.push("mosdepth.region.dist.txt".into());

        let mut z = bed(prefix, "regions.bed.gz", threads)?;
        for (r, x) in regions.iter().zip(&d.regions) {
            write!(z, "{}\t{}\t{}\t", names[r.tid], r.start, r.end)?;
            if let Some(n) = &r.name {
                write!(z, "{n}\t")?;
            }
            writeln!(z, "{:.2}", x.bases as f64 / (r.end - r.start) as f64)?;
        }
        close(z)?;
        made.push("regions.bed.gz".into());

        if !d.plan.thresholds.is_empty() {
            let mut z = bed(prefix, "thresholds.bed.gz", threads)?;
            write!(z, "#chrom\tstart\tend\tregion")?;
            for t in &d.plan.thresholds {
                write!(z, "\t{t}X")?;
            }
            writeln!(z)?;
            for (r, x) in regions.iter().zip(&d.regions) {
                write!(z, "{}\t{}\t{}\t{}", names[r.tid], r.start, r.end, r.name.as_deref().unwrap_or("unknown"))?;
                for n in &x.at_least {
                    write!(z, "\t{n}")?;
                }
                writeln!(z)?;
            }
            close(z)?;
            made.push("thresholds.bed.gz".into());
        }
    }
    if d.plan.per_base {
        let mut z = bed(prefix, "per-base.bed.gz", threads)?;
        for (n, runs) in names.iter().zip(&d.runs) {
            for (a, b, v) in runs {
                writeln!(z, "{n}\t{a}\t{b}\t{v}")?;
            }
        }
        close(z)?;
        made.push("per-base.bed.gz".into());
    }
    Ok(made)
}

type Bed = BufWriter<gc_io::bgzf::MtWriter<std::fs::File>>;

fn bed(prefix: &str, end: &str, threads: usize) -> io::Result<Bed> {
    let f = std::fs::File::create(format!("{prefix}.{end}"))?;
    Ok(BufWriter::with_capacity(1 << 16, gc_io::bgzf::MtWriter::new(f, threads, 1)))
}

fn close(z: Bed) -> io::Result<()> {
    z.into_inner().map_err(|e| e.into_error())?.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn distribution_counts_down() {
        let mut o = Vec::new();
        super::dist(&mut o, "chr1", &[5, 0, 5]).unwrap();
        assert_eq!(String::from_utf8(o).unwrap(), "chr1\t2\t0.50\nchr1\t1\t0.50\nchr1\t0\t1.00\n");
    }
}
