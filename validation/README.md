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

## Other sequencing machines

`platforms` compares the genotypes of further files of HG002 with the same benchmark, with and
without the check for lost reads: PacBio HiFi, Element and BGISEQ, all public files of GIAB and their
makers, read at every eighth or fourth site of the table.

```
cargo run --release --bin qc-wgs-validate -- platforms giab validation/results hifi.bam element.bam bgi.bam
```

Result: `platforms.tsv`. In the BGISEQ file 10 genotypes were wrong, all of them mixed sites called
homozygous: it was aligned to GRCh38 with ALT sequences without marking them as such, and at 69 of
109 covered places with an ALT or patch sequence most reads have a MAPQ below 20. In twelve files
aligned otherwise that is so at one place at most. The limits (15 % of the reads at a single site, a
fifth of the places) were set on this file, so it is not unseen data for them. The check leaves about
0.6 % of the right genotypes open in the GIAB files.

## Close relatives as the source of foreign DNA

`family` mixes HG002, HG003 and HG004 (child, father, mother) like `mixtures`. A parent shares half of the
alleles, so an estimate for a stranger finds only about half of their DNA. The three files contain
about 0.8 % DNA of other GIAB samples before anything is mixed in; the truth here is only what was mixed, so
shares below 1 % and the range do not say much. Results: `family.tsv` and `family_all.tsv` with the
relation that was found.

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

Results of commit e1d6fe0 on HG002 (30x, 703,028,545 records, macOS on Apple M5 with 16 GB, BAM on an
external disk): `originals.tsv` (part `genome`, `chr20` for FastQC, `sample` for TelSeq) and
`originals_times.tsv`. The first qc-wgs run took 187 s, the two later ones, in turn with mosdepth,
248 s; there qc-wgs was no faster than mosdepth
alone. samtools flagstat was held up by the disk (392 MB/s).

### Where the results differ

- **mosdepth.** It takes the overlap of a pair off only when the pair is flagged as proper; qc-wgs does
  so for every pair, since both reads are one molecule: 54,300 positions. With `QC_WGS_OVERLAP=proper`
  2,660 of 3.1 billion positions differ, each by one, where mosdepth counts one read less. This fits its
  source: when both reads align without gaps, it takes the overlap off up to the end of the first
  read, also when the second, shorter read ended before. The file has reads of different
  lengths; the pairs concerned were not counted one by one.
- **VerifyBamID2.** See GIAB above: the DNA is really there, and both programs find less than the known
  genotypes show. The public file of the same sample was used there, not this one.
- **Somalier.** A homozygous site with more than 1 % other bases stays open, at 30x a single base.
- **FastQC.** GC per read comes from the first 100 bases of a read of 151. Repeated reads are followed for
  the first 100,000 different sequences, in a sorted BAM the start of the chromosome. On chr20 of the
  public file a full count left 82.2 % of all reads (85.9 % and 86.5 % for each mate on its own), that
  rule, computed again, 92.0 %, and qc-wgs 86.2 % and 86.7 % for each mate.
- **TelSeq.** Given the read length (`-r`), the results agree. Without it, reads with more than 16 repeats
  are left out.

## Foreign DNA with few reads

`thinned` draws 90 to 2 % of the read pairs of the seven GIAB files and the four people of the 1000
Genomes Project, five times each, as they are and with 5 % of the next person mixed in.

```
cargo run --release --bin qc-wgs-validate -- thinned validation/results giab/HG001.bam ... NA19017.bam
```

`thinned.tsv` compares the share with the mean of the same person at the largest depth and counts how often
the range (`bereich`) contains it. Without mixing it does in 323 of 330 files, with 5 % of another
person in 298 of 330: at a few x the ancestry of the second person is not yet clear.

## Sex chromosomes

`sex` counts the reads per 100 kb from the indexes of the files of the 1000 Genomes Project (a CRAI
names the slices, a BAI the place in the file for every 16,384 positions) and gives them to the same
rule as the program. The truth is the sex in the pedigree.

```
python3 tools/fetch_indexes.py indexes
cargo run --release --bin qc-wgs-validate -- sex indexes PEDIGREE.txt validation/results
```

`sex.tsv` counts the results, also for the rule from the mean coverage used before (an index counts
duplicates too, so means of Y are higher here than in the program: 0.09 against 0.06 for HG00097); `sex_all.tsv` has
every file. None of 5,006 files gets the wrong sex. 57 files of 35 people stay unclear; 22 of these people do so in both
of their files, made years apart, so the reason lies in the DNA. The DNA comes from cell lines,
which can lose an X or a Y. The limits were set on these files.
