# Report part and page

- `PREFIX.report.json` (schema `genome.report.v1`): the key findings and run quality, for the
  overall report of Genome, which assembles such parts and computes nothing itself.
- `PREFIX.html`: a page for people, one file that needs no network.

Both come only from the result `PREFIX.json`. They can be made again without the reads, also from
the `.bamqc.json` that `genome fq2bam` writes while it makes a BAM:

```
qc-wgs report --from RESULT.json --out PREFIX [--sample NAME]
```

## Fields

| Field | Content |
|---|---|
| `head` | title, tool, version, commit, `counted_by` (the program that counted), sample, inputs, assembly, data, runtime, `result` (file, schema, CRC-32), research-use notice |
| `findings` | key findings: `id`, `text`, `certainty.level` (`certain`, `partial`, `none` = not determined) and `source` (file and path of the value) |
| `results` | tables `counts`, `chromosomes`, `ancestry` |
| `quality` | `ok` and per figure `value`, `ok` and `requirement` |
| `meaning`, `method`, `limits`, `references` | texts of the report |
| `messages` | all texts in German (`de`) and English (`en`), Fluent syntax, one message per line |
| `checksum` | CRC-32 of the part as compact JSON without this field |

A text is `{"key": ..., "args": ...}`; the message of that key with the arguments filled in is the
sentence to show. An argument can itself be such a text.

## Findings and limits

| Finding | From | Limit in `quality` |
|---|---|---|
| `coverage` | autosomes, without duplicates | mean at least 20x |
| `mapped` | primary reads with a place | at least 95 % |
| `duplicates` | flag 1024 among primary reads | at most 20 % |
| `sex` | coverage of X and Y relative to the autosomes | |
| `foreign-relative` | whether the foreign DNA is that of a close relative, or its share in that case | |
| `foreign-dna` | common SNVs ([method](method.md)) | below 2 % |
| `ancestry` | common SNVs | |
| `read-quality` | bases of all primary reads | at least 80 % from Q30 |
| `telomere` | reads of telomere repeats | |

Foreign DNA and ancestry are `certain` from 5,000 sites and a median depth of 10, `partial` from
1,000 sites and not stated below.
