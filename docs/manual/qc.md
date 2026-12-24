# Counting a file

```
qc-wgs qc --bam FILE.bam --out PREFIX [--threads N]
qc-wgs qc --cram FILE.cram [--ref REF.fa] --out PREFIX [--threads N]
qc-wgs qc --fastq R1.fq.gz [--fastq2 R2.fq.gz] --out PREFIX [--threads N]
```

- BAM and CRAM must be sorted by position (otherwise QC-E018).
- With an index next to a BAM (`FILE.bam.bai`, `FILE.bai` or `.csi`), the file is read in parts at
  contig borders, side by side. Each part must end exactly where the next begins; if not (an old
  index, or one of another file), or without an index, the file is read from start to end. The
  result is the same, and the log names the way.
- A CRAM needs `--ref` with the FASTA it was made with, unless it holds its bases itself.
- A FASTQ may be plain or gzip and gives the read quality only. `--fastq2` must hold as many reads.
- `--threads` defaults to all cores. The result does not depend on it.
- `--sample NAME` sets the name in the report (default: `SM` of the read group, else the last part
  of PREFIX).
- `--trace depth,contigs` writes details of these subjects to the [log](log.md).

## Coverage files

These options write the files of mosdepth, for programs that read them ([output](output.md)).
Coverage is counted per fragment: where the two reads of a pair overlap, the fragment counts once.
mosdepth does that only for pairs flagged as proper; qc-wgs does it for every pair on one contig.
The result names how many bases that is (`fragmente.davon_nicht_richtiges_paar`); `QC_WGS_OVERLAP=proper` counts them as mosdepth does.

| Option | Effect |
|---|---|
| `--mosdepth` | distribution and summary over the genome |
| `--by BED` or `--by WINDOW` | also per region of a BED file, or per window of WINDOW bases |
| `--thresholds 1,10,20` | with `--by`: bases of each region with at least these depths |
| `--per-base` | depth of every position as intervals |
| `--mapq N` | coverage per fragment only from reads with at least this mapping quality |

Written files: `PREFIX.json`, `PREFIX.report.json`, `PREFIX.html`, `PREFIX.log.jsonl` and
`PREFIX.log.txt`. Results are written under a temporary name (`.part`) and renamed when complete.
The key findings also go to standard output. Exit code 0: done; 1: an error with its
[code](errors.md); 2: wrong command line. `qc-wgs --version` prints version and commit.
