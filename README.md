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

How it works: [workflow](docs/ablauf.html) ([Deutsch](docs/ablauf.de.html)). The
[manual](docs/manual/README.md) covers every command, file, [method](docs/manual/method.md)
and [error code](docs/manual/errors.md).

## Validation

3,202 people of the 1000 Genomes Project, with the pedigree and the sampled group as truth
([method and limits](validation/README.md)):

| Question | Right | Total |
|---|---|---|
| Parent and child recognised | 1,206 | 1,206 |
| Siblings recognised | 5 | 5 |
| Largest ancestry share fits, EAS | 585 | 585 |
| Largest ancestry share fits, EUR | 633 | 633 |
| Largest ancestry share fits, SAS | 601 | 601 |
| Largest ancestry share fits, AFR | 891 | 893 |
| Largest ancestry share fits, AMR | 378 | 490 |

Of 5,123,590 pairs that the pedigree does not list as related, 21 were called parent and child or
siblings.

Coverage per fragment, against plain counting of every position in regions of HG00096: 0 of
10,017,345 covered positions differ.

Foreign DNA, on real reads of four people of EUR, EAS and AFR mixed in known shares, 60 mixtures
per share. Largest error in percentage points, with an ancestry of its own for the foreign person
(used) and with one ancestry for both:

| Foreign DNA | Largest error | With one ancestry |
|---|---|---|
| 0 % | 0.02 | 0.02 |
| 1 % | 0.11 | 0.53 |
| 3 % | 0.20 | 1.19 |
| 5 % | 0.38 | 1.59 |
| 10 % | 0.62 | 2.16 |
| 20 % | 0.73 | 2.79 |

Genotypes of the fingerprint, against the benchmark genotypes of GIAB (30x):

| Sample | Sites | Right | Wrong | Left open |
|---|---|---|---|---|
| HG002 | 11,917 | 11,902 | 0 | 15 |
| HG003 | 11,870 | 11,843 | 0 | 27 |
| HG004 | 11,872 | 11,851 | 2 | 19 |

Foreign DNA in the public 30x files of the seven GIAB samples, which were sequenced together. The
real share comes from the known genotypes of the other six, without allele frequencies. DNA of
relatives shows less, because they share alleles with the sample (HG003 and HG004 are the parents
of HG002, HG006 and HG007 those of HG005); the visible share is what the same bases look like if
they came from an unrelated person:

| Sample | Real share | Visible share | Found |
|---|---|---|---|
| HG001 | 0.89 % | 0.85 % | 0.91 % |
| HG002 | 0.81 % | 0.62 % | 0.65 % |
| HG003 | 0.93 % | 0.76 % | 0.80 % |
| HG004 | 0.83 % | 0.69 % | 0.72 % |
| HG005 | 0.92 % | 0.92 % | 0.92 % |
| HG006 | 0.52 % | 0.39 % | 0.48 % |
| HG007 | 0.53 % | 0.44 % | 0.56 % |

The same files and the four people above with fewer and fewer reads: largest difference from the share
at full depth in percentage points, and how often the 95 % range of the result contains that share:

| Mean depth | Largest difference | Range holds |
|---|---|---|
| 27.7x | 0.03 | 55 of 55 |
| 9.2x | 0.42 | 54 of 55 |
| 4.6x | 0.62 | 51 of 55 |
| 2.1x | 0.97 | 54 of 55 |
| 1.2x | 1.27 | 55 of 55 |
| 0.6x | 4.80 | 54 of 55 |

Sex chromosomes of the people of the 1000 Genomes Project against the pedigree, two independent files
per person, reads counted from the indexes:

| Reference | Pedigree | People | Same | Other | Unclear |
|---|---|---|---|---|---|
| GRCh37 | XX | 1,271 | 1,249 | 0 | 22 |
| GRCh37 | XY | 1,233 | 1,229 | 0 | 4 |
| GRCh38 | XX | 1,270 | 1,245 | 0 | 25 |
| GRCh38 | XY | 1,232 | 1,226 | 0 | 6 |

### Next to the tools it replaces

HG002 at 30x (BAM of 42 GB, Mac with M5, read from one external disk, 4 threads; qc-wgs and mosdepth
three runs, the others one; FastQC on chr20, TelSeq on one pair of twenty, one thread each):

| Tool | Result | qc-wgs | Tool time | qc-wgs time |
|---|---|---|---|---|
| samtools 1.23.1 flagstat | 7 counts | all equal | 108 s | in the same pass |
| mosdepth 0.3.14 | mean 28.67x | 28.67x | 236 to 241 s | 187 to 249 s for everything |
| VerifyBamID2 2.0.3 | 0.58 % foreign | 0.65 % | 179 s | in the same pass |
| Somalier 0.3.2 | 11,494 genotypes | 12,315 | 15 s | in the same pass |
| FastQC 0.13.0 | adapters, qualities, bases | equal; GC per read and repeats differ | 56 s | 7 s |
| TelSeq 0.0.2 | 3.789 kb | 3.788 kb | 339 s | 19 s |

Where results differ, the [validation](validation/README.md#where-the-results-differ) says why and who
is right.

## As a library

Genome 4 counts with the same code while it writes a BAM. Without the program the crate has no
dependencies:

```toml
qc-wgs = { git = "https://github.com/pjlabsdev/qc-wgs", rev = "...", default-features = false }
```

The feature `facts` adds the counts as the JSON of genome.bamqc.v1 (`qc_wgs::facts::fingerprint_json`,
`readqc_json`, `fragments_json`) and needs only `serde_json`.

## License

MIT. The site table was made from gnomAD v4.1.
