# Error codes

Every run that ends with an error names one of these codes on stderr and in the run log. The codes
never change their meaning. Exit code: 2 for QC-E001, 1 for all others.

## QC-E001: wrong command line

- Cause: an option is missing or unknown.
- What to do: run qc-wgs without arguments to see the usage lines.

## QC-E010: input file not found

- Cause: a FASTQ, BAM, CRAM, BED or reference path does not exist.
- What to do: check the path; paths with spaces must be quoted.

## QC-E011: input file empty

- Cause: a file of size 0, often an interrupted download or copy.
- What to do: copy or download the file again.

## QC-E012: input is a folder

- Cause: a folder was given where a file is expected.
- What to do: give the file inside the folder.

## QC-E014: input damaged

- Cause: the file is not valid or ends early (truncated download, failing disk, wrong file type).
- What to do: check the file and copy it again.

## QC-E016: text file malformed

- Cause: a FASTQ read or a BED line does not follow the format, or two FASTQ files do not hold the same number of reads.
- What to do: give the R1 and R2 files of the same run, or correct the line named in the message.

## QC-E017: reference needed for this CRAM

- Cause: the CRAM does not hold its bases, and no reference FASTA was given.
- What to do: give the reference FASTA the CRAM was made with (--ref) and create its index with gc-io faidx or samtools faidx.

## QC-E018: input not sorted by position

- Cause: the records of the BAM or CRAM are not in the order of the reference.
- What to do: sort the file by position, e.g. with genome sort.

## QC-E020: results cannot be written

- Cause: the output folder does not exist or is read-only, or the disk is full.
- What to do: choose a writable folder with free space for --out.

## QC-E021: result file unreadable

- Cause: the JSON or log given is missing or was not written by qc-wgs or genome fq2bam.
- What to do: give the PREFIX.json of a run of qc-wgs or the .bamqc.json of genome fq2bam.

## QC-E022: sample cannot be compared

- Cause: the result holds no fingerprint (unknown reference genome, switched off) or one of another site table.
- What to do: run qc-wgs qc again on the BAM or CRAM of that sample.

## QC-E099: internal error

- Cause: a state the program does not expect (a bug).
- What to do: send the diagnostic package (qc-wgs diag PREFIX) with a description to the issue tracker.
