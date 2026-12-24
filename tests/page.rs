//! The page holds both languages and both tabs without scripts, and shows what the result holds.
mod common;
use common::*;

#[test]
fn both_languages_and_tabs() {
    let d = Dir::new("page");
    let b = d.path("a.bam");
    bam(&b, "S<1>", &founder(1, 3), None, 12, 7);
    ok(&run_env(&["qc", "--bam", &b, "--out", &d.path("a")], &[("QC_WGS_LANG", "de")]));
    let page = std::fs::read_to_string(d.path("a.html")).unwrap();
    let main = |code: &str| {
        let from = page.find(&format!("<main class=\"l-{code}\"")).unwrap();
        let end = page[from..].find("</main>").unwrap();
        page[from..from + end].to_string()
    };
    let (en, de) = (main("en"), main("de"));
    for m in [&en, &de] {
        assert!(m.contains("class=\"tab-r\"") && m.contains("class=\"tab-d\""));
        assert!(m.contains("S&lt;1&gt;") && !m.contains("S<1>"));
        // no message without its text, no unfilled argument
        assert!(!m.contains(">[") && !m.contains("{ $"), "unresolved message");
    }
    // the same structure in both languages
    for tag in ["<h2>", "<svg", "<tr>", "<li>"] {
        assert_eq!(en.matches(tag).count(), de.matches(tag).count(), "{tag}");
    }
    assert!(en.contains("Key findings") && !en.contains("Kernaussagen") && !en.contains('ä') && !en.contains('ß'));
    assert!(de.contains("Kernaussagen") && !de.contains("Key findings"));
    assert!(page.contains("id=\"L-de\" aria-label=\"Deutsch\" checked"), "opens in the language of the system");
    assert!(!page.contains("src=\"http") && !page.contains("@import"), "loads nothing");
}
