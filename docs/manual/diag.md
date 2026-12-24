# Diagnostic package

`qc-wgs diag PREFIX` writes `PREFIX.diag.tar` with the run log (`diag.log.jsonl`, `diag.log.txt`)
and the program version. It holds no reads, no read names and no results, so it can be attached to
a bug report. A missing log ends with QC-E021.
