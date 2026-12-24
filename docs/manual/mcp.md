# MCP server

`qc-wgs mcp` is a Model Context Protocol server over standard input and output (JSON-RPC 2.0, one
message per line), so that Claude and other agents can run qc-wgs and read what it did. It shows
the same data as the result files and the run log, never other data. It works only on this
computer: it starts qc-wgs itself as a child process and reads files; nothing goes over the
network. Runs started by the server end with it.

```json
{"mcpServers": {"qc-wgs": {"command": "/path/to/qc-wgs", "args": ["mcp"]}}}
```

## run_start

Starts a run. `inputs` (one BAM or CRAM, one or two FASTQ), `prefix`, optional `threads`,
`reference` (CRAM), `by` (BED file or window) and `trace`. Returns `run_id`, `prefix` and the log
path.

## run_status

State (running, finished, failed, cancelled; for a prefix without run_id: finished, failed, running
or interrupted), last step, last progress event with time left, error and end event.

## run_cancel

Stops a run this server started. Partial files stay; the log ends without `end_run`.

## result_read

PREFIX.report.json, or with `part` = `facts` PREFIX.json; `section` gives one part of it.

## log_read

Events of PREFIX.log.jsonl filtered by `kind`, `step`, `contains` and `after_seq`, at most `limit`
(default 200, the last ones).

## explain

All decisions and trace events of one subject (e.g. `sex`, `foreign_dna`, `assembly`) with a
one-line summary each, and the errors of the run.

## relate

Compares the results of two or more samples ([relate](relate.md)) and returns the pairs.

## version

Version and commit, the schemas, and the built-in site table.

## Resources

The manual pages (`qc-wgs://manual/NAME`) and the result and log files of the runs started by this
server (`file://`).
