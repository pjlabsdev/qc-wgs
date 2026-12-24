qc-wgs: quality of a sample from whole-genome sequencing: coverage, mapped reads, duplicates, sex,
foreign DNA, ancestry, read quality and telomere length. Research use only, not a diagnosis.

Start
  macOS    double-click qc-wgs-start.command
           (first time: System Settings > Privacy & Security > "Open Anyway")
  Linux    ./qc-wgs-start.command in a terminal
  Windows  double-click qc-wgs-start.bat

Drag a BAM, CRAM or FASTQ (R1) into the window. BAM and CRAM must be sorted by position. A CRAM
usually needs the reference genome it was made with; the window asks for it. The results go to
Downloads/qc-wgs-<sample>:
  <sample>.html          result page, English and German
  <sample>.json          every count
  <sample>.report.json   key findings for Genome
  <sample>.log.jsonl     run log

By hand:
  qc-wgs qc --bam SAMPLE.bam --out OUT/SAMPLE
  qc-wgs qc --cram SAMPLE.cram --ref GENOME.fa --out OUT/SAMPLE
  qc-wgs qc --fastq R1.fq.gz --fastq2 R2.fq.gz --out OUT/SAMPLE

Manual: https://github.com/pjlabsdev/qc-wgs/tree/main/docs/manual
