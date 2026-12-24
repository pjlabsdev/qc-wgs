# Changelog

## Unreleased

- `qc-wgs qc` counts a BAM, CRAM or FASTQ in one pass: records by kind, coverage per read and per
  fragment, duplicates, sex, read quality, telomere length, fingerprint, ancestry and foreign DNA.
  Writes PREFIX.json (genome.bamqc.v1), PREFIX.report.json (genome.report.v1), PREFIX.html and the
  run log (genome.log.v1). A BAM with an index is read in parts side by side (`QC_WGS_PARTS=0`:
  from start to end); the result is the same for every number of threads.
- Coverage files of mosdepth: `--mosdepth`, `--by`, `--thresholds`, `--per-base`.
- `qc-wgs report`: report and page again from a result, also from `genome fq2bam`.
- `qc-wgs relate`: relatedness of samples from their fingerprints, also between GRCh38 and GRCh37.
- `qc-wgs mcp`, `diag` and `update`, stable error codes, manual.
- Read quality is counted several times faster (`ReadCounter`), with the same result: bases
  and qualities go to small counters first, and adapters and telomere repeats are searched exactly
  only in reads where a fast comparison allows a hit.
- Repeated reads, frequent sequences, quality per tile and ratings by the limits of FastQC. The
  sample is chosen by hashes over the whole file, so the result does not depend on the order.
- `qc-wgs-validate` measures relatedness and ancestry on 3,202 people of the 1000 Genomes Project.
- The counting code comes from Genome 4 (gc-bam) and is now kept here. Without the feature
  `program` the crate has no dependencies.
