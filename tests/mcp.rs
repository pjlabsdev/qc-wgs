//! Starts `qc-wgs mcp`, calls every tool on a synthetic sample and checks the answers.
mod common;
use common::*;
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

#[test]
fn every_tool_answers() {
    let d = Dir::new("mcp");
    let b = d.path("a.bam");
    bam(&b, "S", &founder(1, 3), None, 12, 7);
    let prefix = d.path("S");
    let mut child = Command::new(env!("CARGO_BIN_EXE_qc-wgs")).arg("mcp").stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    let mut inp = child.stdin.take().unwrap();
    let mut out = BufReader::new(child.stdout.take().unwrap());
    let mut id = 0;
    let mut call = |method: &str, params: Value| -> Value {
        id += 1;
        writeln!(inp, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).unwrap();
        let mut l = String::new();
        out.read_line(&mut l).unwrap();
        let v: Value = serde_json::from_str(&l).unwrap();
        assert_eq!(v["id"], id);
        v["result"].clone()
    };
    assert_eq!(call("initialize", json!({"protocolVersion": "2025-06-18"}))["serverInfo"]["name"], "qc-wgs");
    let names: Vec<String> = call("tools/list", json!({}))["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    assert_eq!(names, ["run_start", "run_status", "run_cancel", "result_read", "log_read", "explain", "relate", "version"]);
    let mut tool = |name: &str, args: Value| -> Value {
        let r = call("tools/call", json!({"name": name, "arguments": args}));
        assert_eq!(r["isError"], false, "{name}: {r}");
        r["structuredContent"].clone()
    };
    let run_id = tool("run_start", json!({"inputs": [b], "prefix": prefix, "trace": "depth"}))["run_id"].clone();
    let mut state = Value::Null;
    for _ in 0..600 {
        state = tool("run_status", json!({"run_id": run_id}))["state"].clone();
        if state != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(state, "finished");
    assert_eq!(tool("result_read", json!({"prefix": prefix}))["schema"], "genome.report.v1");
    assert_eq!(tool("result_read", json!({"prefix": prefix, "part": "facts", "section": "referenz"})), json!({"referenz": "GRCh38"}));
    assert!(tool("log_read", json!({"prefix": prefix, "kind": "decision"}))["matched"].as_u64().unwrap() >= 5);
    assert_eq!(tool("explain", json!({"prefix": prefix, "subject": "assembly"}))["decisions"][0]["decision"], "GRCh38");
    assert_eq!(tool("explain", json!({"prefix": prefix, "subject": "depth"}))["trace"].as_array().unwrap().len(), 2);
    assert_eq!(tool("run_cancel", json!({"run_id": run_id}))["stopped"], false);
    let r = tool("relate", json!({"results": [format!("{prefix}.json"), format!("{prefix}.json")], "prefix": d.path("rel")}));
    assert_eq!(r["result"]["pairs"][0]["relation"], "same");
    assert_eq!(tool("version", json!({}))["site_table"]["sites"], 12721);
    assert!(call("resources/list", json!({}))["resources"].as_array().unwrap().iter().any(|r| r["uri"] == "qc-wgs://manual/log"));
    let page = call("resources/read", json!({"uri": "qc-wgs://manual/mcp"}));
    assert!(page["contents"][0]["text"].as_str().unwrap().starts_with("# MCP server"));
    drop(inp);
    let _ = child.wait();
}
