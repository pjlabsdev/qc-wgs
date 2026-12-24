# qc-wgs

Quality of a sample from whole-genome sequencing, in one pass over a BAM, CRAM or FASTQ: coverage,
mapped reads, duplicates, sex, foreign DNA, ancestry, read quality, telomere length and
relatedness.

One program without any dependency stands for FastQC, mosdepth, samtools flagstat, TelSeq,
Somalier and VerifyBamID2. It is written completely in Rust, runs on macOS, Linux and Windows, and
everything stays on your computer.

**Research use only.** In development; no release yet.

## Quick start

```
cargo build --release
target/release/qc-wgs qc --bam SAMPLE.bam --out SAMPLE
```

`SAMPLE.html` shows the result, `SAMPLE.report.json` holds the key findings for programs, and
`SAMPLE.json` every count. The input must be sorted by position; with its index a BAM is read in
parts side by side.

| Command | Purpose |
|---|---|
| [`qc-wgs qc`](docs/manual/qc.md) | count a BAM, CRAM or FASTQ; coverage files as from mosdepth |
| [`qc-wgs report`](docs/manual/report.md) | report and page again from a result, also of `genome fq2bam` |
| [`qc-wgs relate`](docs/manual/relate.md) | same person, parent and child, siblings or unrelated |
| [`qc-wgs mcp`](docs/manual/mcp.md) | server for Claude and other agents |

The [manual](docs/manual/README.md) covers every command, file, [method](docs/manual/method.md)
and [error code](docs/manual/errors.md).

## As a library

Genome 4 counts with the same code while it writes a BAM. Without the program the crate has no
dependencies:

```toml
qc-wgs = { git = "https://github.com/pjlabsdev/qc-wgs", rev = "...", default-features = false }
```

## License

MIT. The site table was made from gnomAD v4.1.
