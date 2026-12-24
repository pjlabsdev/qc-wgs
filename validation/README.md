# Validation

`qc-wgs-validate` measures qc-wgs against truth that does not come from the tools it replaces. It
writes every number that README, report and pull requests use to `validation/results`.

## 1000 Genomes: relatives and ancestry

Truth is the pedigree of the 1000 Genomes Project, with the population group each person was
sampled in. Genotypes come from the high-coverage release (3,202 people, GRCh38).

```
pip install pysam
python3 tools/fetch_genotypes.py data/sites_gnomad41.tsv genotypes
curl -O https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt
cargo run --release --bin qc-wgs-validate -- thousand-genomes genotypes 20130606_g1k_3202_samples_ped_population.txt validation/results
```

| File | Content |
|---|---|
| `thousand_genomes.tsv` | summary: what the pedigree says, what qc-wgs called, how many |
| `thousand_genomes_pairs.tsv` | every pair related by pedigree or by call, with its relatedness |
| `thousand_genomes_ancestry.tsv` | the five shares of every person |

What to keep in mind:

- The pedigree lists only relatives that were known when people were sampled. Pairs called as first
  degree that it does not list are counted as they are, and no attempt is made to explain them away.
- The allele frequencies in the site table are from gnomAD, which contains people of the 1000
  Genomes Project. The ancestry result is therefore not fully independent.
- People of the group AMR have ancestors from several continents, so a largest share other than
  `amr` is no error of the method.
- Genotypes stand in for reads here. Coverage, foreign DNA and the reading of files are not tested
  by this measurement.

## Coverage against plain counting

`coverage` counts every position on its own, one number per base, takes the overlap of each pair
off again, and compares the result with the file `--per-base` of qc-wgs. It shares no counting code
with the program.

```
qc-wgs qc --bam HG00096_regions.bam --out HG00096 --per-base
cargo run --release --bin qc-wgs-validate -- coverage HG00096_regions.bam HG00096.per-base.bed.gz validation/results
```

`HG00096_regions.bam` holds the records of HG00096 (1000 Genomes, high coverage) at
chr20:10000001-14000000, chr21:20000001-23000000, chrX:20000001-22000000, chrY:7000001-8000000 and
chrM, and 50,000 unplaced reads. Result: `coverage.tsv`.

## Foreign DNA: real reads mixed

Reads of four people of the 1000 Genomes Project (HG00096 and HG00097 of EUR, NA18525 of EAS,
NA19017 of AFR) are mixed in every pair and direction, with 0 to 20 % from the second person and
five draws each. The truth is the share of bases at the sites that really came from that person.

```
python3 tools/fetch_reads.py data/sites_gnomad41.tsv HG00097.final.cram GRCh38.fa HG00097.bam   # and the others
cargo run --release --bin qc-wgs-validate -- mixtures validation/results HG00096.bam HG00097.bam NA18525.bam NA19017.bam
```

The CRAM files are in the open bucket `1000genomes` (folder `1000G_2504_high_coverage/data`); the
script reads only the sites from their address. Results: `mixtures.tsv` (per share) and
`mixtures_all.tsv` (every mixture). The five draws of one pair share reads and are not independent
samples.
The columns `..._one_ancestry` give the estimate with the ancestry of the sample for both persons.
The limit from which the estimate with two ancestries is used was set on the pair HG00096 and
HG00097; the four people are therefore not unseen data for it.


## GIAB: genotypes, and foreign DNA that is really there

The public NovaSeq files of HG001 to HG007 (30x, PCR-free) contain a little DNA of each other. At
sites where a sample is homozygous, a base of the other allele comes from somebody else, and the
known genotypes of the other six tell from whom. `giab` fits the shares of the six, of somebody else
(allele frequency of gnomAD) and of read errors to these bases, without the estimate of qc-wgs.
Genotypes are those of the GIAB benchmark 4.2.1 for HG002, HG003 and HG004 and from the reads for
the others.

```
U=https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/novaseq/wgs_pcr_free/30x
python3 tools/fetch_reads.py data/sites_gnomad41.tsv $U/HG002.novaseq.pcr-free.30x.dedup.grch38.bam GRCh38.fa giab/HG002.bam   # and the others
B=https://storage.googleapis.com/deepvariant/case-study-testdata
curl --output-dir giab -O $B/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz -O $B/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed   # and HG003, HG004
cargo run --release --bin qc-wgs-validate -- giab giab validation/results
```

Results: `giab_genotypes.tsv` (also with the limits of Somalier 0.3 on the same counts) and
`giab_foreign.tsv`. A real share rests on 350 to 820 foreign bases, so it is uncertain by 4 to 5 %
of its value. The rules for genotypes and the list of unreliable sites were set on these samples;
they are not unseen data for them.

## The tools that qc-wgs replaces

`tools/compare_originals.sh` runs qc-wgs, mosdepth, VerifyBamID2, Somalier, TelSeq, FastQC and
samtools flagstat on the same BAM, one after the other, and measures time, CPU time and memory
(macOS and Linux). FastQC uses one thread for a file and gets one contig without
supplementary alignments, TelSeq gets one pair of twenty (it needs hours for a genome). Then the results are
put side by side.

```
tools/compare_originals.sh SAMPLE.bam GRCh38.fa OUT_FOLDER
```

It writes `OUT_FOLDER/originals.tsv`, the same in `OUT_FOLDER/part` (FastQC) and
`OUT_FOLDER/sample` (TelSeq), and `OUT_FOLDER/times.tsv`. Somalier gets the sites of qc-wgs, so the genotypes can be compared.
