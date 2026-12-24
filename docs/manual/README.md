# qc-wgs manual

qc-wgs measures the quality of a sample from whole-genome sequencing in one pass over a BAM, CRAM
or FASTQ: coverage, mapped reads, duplicates, sex, foreign DNA, ancestry, read quality, telomere
length, and a fingerprint that tells whether two files are the same person or relatives. Research
use only.

| Page | Content |
|---|---|
| [qc](qc.md) | count a BAM, CRAM or FASTQ (`qc-wgs qc`) |
| [report](report.md) | PREFIX.report.json (genome.report.v1), the page PREFIX.html, and both again from a result (`qc-wgs report`) |
| [relate](relate.md) | relatedness of samples (`qc-wgs relate`) |
| [output](output.md) | PREFIX.json (genome.bamqc.v1) and the coverage files |
| [method](method.md) | how each figure is computed, and the tool it stands for |
| [log](log.md) | run log PREFIX.log.jsonl / .log.txt (genome.log.v1) |
| [mcp](mcp.md) | MCP server for agents (`qc-wgs mcp`) |
| [diag](diag.md) | diagnostic package (`qc-wgs diag`) |
| [update](update.md) | newer release from GitHub (`qc-wgs update`) |
| [switches](switches.md) | environment variables |
| [errors](errors.md) | error codes |
