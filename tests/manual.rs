//! The manual is checked like code: links resolve, every command, option and switch is documented.
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn pages() -> Vec<(String, String)> {
    let mut v = vec![(format!("{ROOT}/README.md"), String::new())];
    v.extend(std::fs::read_dir(format!("{ROOT}/docs/manual")).unwrap().map(|e| (e.unwrap().path().to_string_lossy().into_owned(), String::new())));
    v.into_iter().map(|(p, _)| (p.clone(), std::fs::read_to_string(p).unwrap())).collect()
}

#[test]
fn every_link_resolves() {
    for (f, text) in pages() {
        let dir = std::path::Path::new(&f).parent().unwrap().to_path_buf();
        for l in text.split("](").skip(1).filter_map(|r| r.split(')').next()) {
            if l.starts_with("http") || l.starts_with('#') || l.starts_with("mailto:") {
                continue;
            }
            assert!(dir.join(l.split('#').next().unwrap()).exists(), "{f}: link {l} does not resolve");
        }
    }
}

#[test]
fn every_command_and_option_is_documented() {
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_qc-wgs")).arg("--help").output().unwrap();
    let usage = String::from_utf8_lossy(&o.stdout).to_string();
    let of_command = std::process::Command::new(env!("CARGO_BIN_EXE_qc-wgs")).args(["qc", "--help"]).output().unwrap();
    assert!(of_command.status.success() && of_command.stdout == o.stdout, "qc --help");
    let manual: String = pages().into_iter().map(|p| p.1).collect();
    let mut commands = 0;
    for w in usage.lines().filter_map(|l| l.strip_prefix("  qc-wgs ")).filter_map(|l| l.split_whitespace().next()) {
        commands += 1;
        assert!(manual.contains(&format!("qc-wgs {w}")), "command {w}");
    }
    assert!(commands >= 7);
    for w in usage.split(|c: char| c.is_whitespace() || c == '[' || c == ']').filter(|w| w.starts_with("--")) {
        assert!(manual.contains(w), "option {w}");
    }
    for (k, _) in qc_wgs::runlog::KNOBS {
        assert!(manual.contains(&format!("`{k}`")), "switch {k}");
    }
}

/// one version number everywhere
#[test]
fn versions_agree() {
    let v = env!("CARGO_PKG_VERSION");
    let read = |f: &str| std::fs::read_to_string(format!("{ROOT}/{f}")).unwrap();
    assert!(read("CITATION.cff").contains(&format!("version: {v}\n")));
    assert!(read(".zenodo.json").contains(&format!("\"version\": \"{v}\"")));
}
