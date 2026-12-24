# Switches

| Variable | Default | Effect |
|---|---|---|
| `QC_WGS_PARTS` | on | `0`: a BAM is read from start to end, not in parts at contig borders; same result |
| `QC_WGS_OVERLAP` | all pairs | `proper`: coverage per fragment takes the overlap off only for pairs flagged as proper; the coverage files are then those of mosdepth |
| `QC_WGS_READ_QUALITY` | on | `0`: no read quality and no telomere length |
| `QC_WGS_FINGERPRINT` | on | `0`: no fingerprint, ancestry and foreign DNA |
| `QC_WGS_FOREIGN_ANCESTRY` | on | `0`: foreign DNA is estimated with the ancestry of the sample for both persons, as in 0.2.0 before |
| `QC_WGS_TRACE` | none | subjects followed in the run log, as `--trace` |
| `QC_WGS_LANG` | from `LANG` | first language of the page and of the findings on standard output (`de` or `en`) |
| `QC_WGS_NO_UPDATE` | off | `1`: no look for a newer release at the start of a run in a terminal |

The run log header lists every switch with its default and the ones that are set.
