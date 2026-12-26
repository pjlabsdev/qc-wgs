# Changelog

## Unreleased

- `qc-wgs qc` counts a BAM, CRAM or FASTQ in one pass: records by kind, coverage per read and per
  fragment, duplicates, sex, read quality, telomere length, fingerprint, ancestry and foreign DNA.
  Writes PREFIX.json (genome.bamqc.v1), PREFIX.report.json (genome.report.v1), PREFIX.html and the
  run log (genome.log.v1). A BAM with an index is read in parts side by side (`QC_WGS_PARTS=0`:
  from start to end); the result is the same for every number of threads.
- Coverage files of mosdepth: `--mosdepth`, `--by`, `--thresholds`, `--per-base`. The result names
  the bases on which the count differs from mosdepth by design (pairs not flagged as proper);
  `QC_WGS_OVERLAP=proper` counts them as mosdepth does.
- `qc-wgs report`: report and page again from a result, also from `genome fq2bam`.
- `qc-wgs relate`: relatedness of samples from their fingerprints, also between GRCh38 and GRCh37.
- `qc-wgs mcp`, `diag` and `update`, stable error codes, manual.
- Read quality is counted several times faster (`ReadCounter`), with the same result: bases
  and qualities go to small counters first, and adapters and telomere repeats are searched exactly
  only in reads where a fast comparison allows a hit.
- Repeated reads, frequent sequences, quality per tile and ratings by the limits of FastQC. The
  sample is chosen by hashes over the whole file, so the result does not depend on the order.
- `qc-wgs-validate` measures relatedness and ancestry on 3,202 people of the 1000 Genomes Project.
  It also checks the coverage per fragment against plain counting of every position, and foreign
  DNA on real reads of four people mixed in known shares.
- Foreign DNA from a person of another ancestry is no longer overestimated: both persons get an
  ancestry of their own (`QC_WGS_FOREIGN_ANCESTRY=0`: one for both, as before). The result names
  the ancestry of the foreign DNA when the reads show it clearly (`mit_zwei_herkuenften`).
- Foreign DNA and genotypes, measured on the seven GIAB samples (`qc-wgs-validate giab`):
  - Both reads of a pair at a site are one molecule and count once; if they disagree, neither counts
    (`QC_WGS_FRAGMENT_BASES=0`: every read on its own).
  - Bases of a third allele are no read errors. They made the error rate three times too high, and
    with it the foreign share too low (`QC_WGS_THIRD_ALLELE=0`: as before).
  - A genotype is given only where the reads are clear; before, fixed limits made 17 of 35,665
    genotypes of HG002, HG003 and HG004 wrong, now 2 (`QC_WGS_GENOTYPE=0`: as before).
  - 8 sites whose bases fit no genotype in eleven people no longer count (`QC_WGS_ALL_SITES=1`).
  - The ancestry comes from all counted bases instead of finished genotypes. Below 10x there were none,
    all groups counted alike, and at 2x the foreign share was up to 47 percentage points off, now 2.3
    (`QC_WGS_ANCESTRY=0`: as before).
  - The result gives a 95 % range of the foreign share (`bereich`), also in the report and on the page.
- Foreign DNA of a parent, child or sibling is no longer underestimated from about 10 % on: with 20 % of a
  parent the largest error falls from 7.4 to 1.1 percentage points. Below that the reads cannot tell, and
  the report names both shares (`verunreinigung.verwandte`, `QC_WGS_RELATIVES=0`: as before). None of 540
  mixtures of strangers was taken for relatives.
- The 95 % range of the foreign share includes 3 % for the model: it holds the true share in 178 instead of
  127 of 180 mixtures with 5 to 20 %.
- Sites where reads of one allele may be missing stay open: more than 15 % of the reads also fit
  elsewhere, or the file was aligned with ALT sequences that were not marked as such. In a BGISEQ file
  of HG002, 10 of 2,899 genotypes were wrong, now 0 of 2,851; about 0.6 % of the right genotypes of the
  GIAB files are left open (`QC_WGS_LOST_READS=0`: as before).
- `qc-wgs-validate platforms`: HG002 of other sequencing machines against the benchmark.
- `relate`: with more than 5 % foreign DNA in a sample, only `same` or `unknown` is said. A sample with 20 %
  of a stranger passed for the sibling of that stranger (`QC_WGS_RELATE_FOREIGN=0`: as before).
- No telomere length for files with only parts of the genome.
- Sex comes from the usual instead of the mean coverage of X and Y (`QC_WGS_SEX=0`: as before). Repeats
  on Y draw reads in women too, so on GRCh38 their sex was mostly unclear (HG00097 at 30x: mean of Y
  0.059, limit 0.05; usual coverage 0.002). Of 1,270 women on GRCh38 25 stay unclear, whose coverage of X does not fit. Files with only parts of the genome no longer get a sex. Checked on 5,006
  files of 2,504 people (`qc-wgs-validate sex`): none with the wrong sex.
- `validation/results/originals.tsv`: comparison with the replaced tools on HG002 at 30x.
- Repeated reads are estimated from up to 400,000 instead of 100,000 sequences: on chr20 of HG002
  the error against a full count falls from 1.0 to 0.3 percentage points.
- `qc-wgs-validate originals` and `tools/compare_originals.sh` put the results, time and memory of
  the replaced tools next to those of qc-wgs. `qc-wgs qc --help` shows the usage.
- Workflow figure `docs/ablauf.html` (English) and `docs/ablauf.de.html` (German); start files for
  macOS, Linux and Windows; packages for a release.
- The counting code comes from Genome 4 (gc-bam) and is now kept here. Without the feature
  `program` the crate has no dependencies; the feature `facts` gives the counts as JSON and needs
  only `serde_json`.
