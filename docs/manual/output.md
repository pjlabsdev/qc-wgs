# Result files

## PREFIX.json

Schema `genome.bamqc.v1`, written the same way by `genome fq2bam`: an envelope with `schema`,
`tool`, `version` and `result`. The field names inside `result` are German, as in the first
version of the schema; they do not change any more, only new ones are added.

| Section | Content |
|---|---|
| `datei` | name and size of the input and its index |
| `kopf` | header: sort order, contigs, read groups, programs |
| `saetze` | records by kind like samtools flagstat, passed and failed vendor check |
| `tags` | optional fields and how many records have them |
| `mapq` | distribution of the mapping quality |
| `insertgroesse`, `read_laenge` | distributions with mean, median, 5 % and 95 % |
| `qualitaet` | bases, mean quality, share from Q30 |
| `fehler` | mismatches, inserted, deleted and clipped bases, error rate |
| `abdeckung` | `autosomen` (per read, without duplicates), `fragmente` (overlap of a pair counted once, like mosdepth), `geschlecht` (X and Y relative to the autosomes: `x_zu_autosomen`, `y_zu_autosomen` mean, `x_ueblich`, `y_ueblich` usual coverage, from which `deutung` comes: `XX`, `XY`, `unklar` or, without even coverage of the autosomes, `unbekannt`), `contigs` |
| `lesequalitaet` | per cycle: quality, bases, N, GC; adapters; `wiederholungen` (repeated and frequent reads); `kacheln` (quality per tile); `bewertung` (`gut`, `auffaellig`, `schlecht` by the limits of FastQC, with value and limits); telomere length |
| `fingerabdruck` | genotypes at the common SNVs (`genotypen`, one character per site of the table `tafel`: `0`, `1`, `2` or `.`), `verunreinigung` (foreign DNA: `anteil` is the share used, `bereich` its 95 % range, `verwandte` the share if it comes from a parent, child or sibling, `an_herkunft_angepasst` the estimate with one ancestry for both persons, `mit_zwei_herkuenften` the one with an ancestry for each), `herkunft` (ancestry) |
| `referenz` | GRCh38, GRCh37 or null |

A run on FASTQ holds only `datei`, `qualitaet` and `lesequalitaet`.

## Coverage files

| File | Content |
|---|---|
| `PREFIX.mosdepth.global.dist.txt` | contig, depth, share of positions with at least that depth |
| `PREFIX.mosdepth.summary.txt` | contig, length, bases, mean, min, max |
| `PREFIX.mosdepth.region.dist.txt` | the distribution over the means of the regions (`--by`) |
| `PREFIX.regions.bed.gz` | region and its mean depth (`--by`) |
| `PREFIX.thresholds.bed.gz` | region and its bases from each depth (`--thresholds`) |
| `PREFIX.per-base.bed.gz` | intervals of equal depth (`--per-base`) |
