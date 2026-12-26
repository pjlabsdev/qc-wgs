# Switches

| Variable | Default | Effect |
|---|---|---|
| `QC_WGS_PARTS` | on | `0`: a BAM is read from start to end, not in parts at contig borders; same result |
| `QC_WGS_OVERLAP` | all pairs | `proper`: coverage per fragment takes the overlap off only for pairs flagged as proper; the coverage files are then those of mosdepth |
| `QC_WGS_READ_QUALITY` | on | `0`: no read quality and no telomere length |
| `QC_WGS_FINGERPRINT` | on | `0`: no fingerprint, ancestry and foreign DNA |
| `QC_WGS_FOREIGN_ANCESTRY` | on | `0`: foreign DNA is estimated with the ancestry of the sample for both persons, as in 0.2.0 before |
| `QC_WGS_FRAGMENT_BASES` | on | `0`: at the sites of the fingerprint both reads of a pair count, even where they cover the same bases |
| `QC_WGS_THIRD_ALLELE` | on | `0`: a third allele is not looked for; such sites are used for foreign DNA and the read error rate |
| `QC_WGS_ANCESTRY` | on | `0`: the ancestry comes only from finished genotypes, from 10 bases on |
| `QC_WGS_SEX` | on | `0`: sex from the mean coverage of X and Y, also for files with parts of the genome |
| `QC_WGS_RELATIVES` | on | `0`: foreign DNA is not tested for a parent, child or sibling |
| `QC_WGS_RELATE_FOREIGN` | on | `0`: `relate` names relatives also for samples with more than 5 % foreign DNA |
| `QC_WGS_LOST_READS` | on | `0`: sites where many reads also fit elsewhere (MAPQ below 20), and places with ALT sequences, count too |
| `QC_WGS_GENOTYPE` | on | `0`: genotypes by fixed limits of the allele share (0.15, 0.2, 0.8, 0.85) |
| `QC_WGS_ALL_SITES` | off | `1`: the 8 unreliable sites of the table count too |
| `QC_WGS_TRACE` | none | subjects followed in the run log, as `--trace` |
| `QC_WGS_LANG` | from `LANG` | first language of the page and of the findings on standard output (`de` or `en`) |
| `QC_WGS_NO_UPDATE` | off | `1`: no look for a newer release at the start of a run in a terminal |

The run log header lists every switch with its default and the ones that are set.
