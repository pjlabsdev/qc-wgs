# Run log

Every run writes a log next to its results:

- `PREFIX.log.jsonl`: one JSON object per line, schema `genome.log.v1`, for programs
- `PREFIX.log.txt`: the same events as readable lines, for people

Both are written line by line at once, so the log of an interrupted run is readable up to the
point where it stopped. The log names files without their folders and never holds read sequences,
base qualities or read names.

| Kind | When | Fields besides `schema`, `seq`, `t` (seconds) and `kind` |
|---|---|---|
| `header` | first line | `tool`, `version`, `commit`, `platform`, `mode`, `command`, `parameters`, `environment_set`, `defaults`, `inputs` (name, bytes, CRC-32), `reference` |
| `begin`, `end` | a step starts, ends | `step`; at the end `seconds`, `peak_mb` (Linux) and `counts` |
| `progress` | every 10 seconds | `step`, `done`, `total` (MB of the input; for a CRAM Mb of the genome), `eta_s` |
| `decision` | the program decided something on its own | `step`, `subject`, `decision`, `reason`, `values` |
| `trace` | detail for subjects named with `--trace` | `subject`, `what`, `values` |
| `note`, `warn` | a message | `step`, `text` |
| `error` | the run ends with an error | `code`, `message`, `what`, `cause`, `fix` ([error codes](errors.md)) |
| `end_run` | last line of a finished run | `ok`, `seconds`, `peak_mb`, `outputs` |

A run that ends without `end_run` was interrupted. A run that fails has an `error` event as its
last line.

Steps of `qc`: `count`, `evaluate`, `coverage files` and `write`. Subjects of its decisions:
`parts` (why a BAM was read from start to end), `assembly`, `sex`, `foreign_dna`, and one per limit
of the [report](report.md). `relate` has the steps `read` and `compare`, and one decision per pair.

If the log of the run that made the result is in the way of `qc-wgs report`, it is kept.
