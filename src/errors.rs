//! Stable error codes. Every way a run can end with an error has a code here, with what happened,
//! the usual cause and what to do. The codes never change their meaning; new ones get new numbers.
//! docs/manual/errors.md documents each code (a test checks that every code is there).

pub struct Code {
    pub code: &'static str,
    pub what: &'static str,
    pub cause: &'static str,
    pub fix: &'static str,
}

pub const CODES: &[Code] = &[
    Code { code: "QC-E001", what: "wrong command line", cause: "an option is missing or unknown", fix: "run qc-wgs without arguments to see the usage lines" },
    Code { code: "QC-E010", what: "input file not found", cause: "a FASTQ, BAM, CRAM, BED or reference path does not exist", fix: "check the path; paths with spaces must be quoted" },
    Code { code: "QC-E011", what: "input file empty", cause: "a file of size 0, often an interrupted download or copy", fix: "copy or download the file again" },
    Code { code: "QC-E012", what: "input is a folder", cause: "a folder was given where a file is expected", fix: "give the file inside the folder" },
    Code { code: "QC-E014", what: "input damaged", cause: "the file is not valid or ends early (truncated download, failing disk, wrong file type)", fix: "check the file and copy it again" },
    Code { code: "QC-E016", what: "text file malformed", cause: "a FASTQ read or a BED line does not follow the format, or two FASTQ files do not hold the same number of reads", fix: "give the R1 and R2 files of the same run, or correct the line named in the message" },
    Code { code: "QC-E017", what: "reference needed for this CRAM", cause: "the CRAM does not hold its bases, and no reference FASTA was given", fix: "give the reference FASTA the CRAM was made with (--ref) and create its index with gc-io faidx or samtools faidx" },
    Code { code: "QC-E018", what: "input not sorted by position", cause: "the records of the BAM or CRAM are not in the order of the reference", fix: "sort the file by position, e.g. with genome sort" },
    Code { code: "QC-E020", what: "results cannot be written", cause: "the output folder does not exist or is read-only, or the disk is full", fix: "choose a writable folder with free space for --out" },
    Code { code: "QC-E021", what: "result file unreadable", cause: "the JSON or log given is missing or was not written by qc-wgs or genome fq2bam", fix: "give the PREFIX.json of a run of qc-wgs or the .bamqc.json of genome fq2bam" },
    Code { code: "QC-E022", what: "sample cannot be compared", cause: "the result holds no fingerprint (unknown reference genome, switched off) or one of another site table", fix: "run qc-wgs qc again on the BAM or CRAM of that sample" },
    Code { code: "QC-E099", what: "internal error", cause: "a state the program does not expect (a bug)", fix: "send the diagnostic package (qc-wgs diag PREFIX) with a description to the issue tracker" },
];

pub fn find(code: &str) -> Option<&'static Code> {
    CODES.iter().find(|c| c.code == code)
}

/// end the run: message on stderr with the code and what to do, event in the run log; exit code 2
/// for a wrong command line, else 1
pub fn fail(code: &str, msg: &str) -> ! {
    eprintln!("error {code}: {msg}");
    if let Some(c) = find(code) {
        eprintln!("  what to do: {}", c.fix);
    }
    crate::runlog::error(code, msg);
    std::process::exit(if code == "QC-E001" { 2 } else { 1 })
}

/// panics become QC-E099 with their place in the code, in the log and on stderr
pub fn install_panic_hook() {
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        let msg = info.payload().downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| info.payload().downcast_ref::<String>().cloned()).unwrap_or_default();
        crate::runlog::error("QC-E099", &format!("{msg} at {at}"));
        prev(info);
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_unique_and_documented() {
        let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/manual/errors.md")).unwrap();
        let mut seen = std::collections::HashSet::new();
        for c in CODES {
            assert!(seen.insert(c.code), "{} twice", c.code);
            assert!(doc.contains(&format!("## {}", c.code)), "{} missing in docs/manual/errors.md", c.code);
        }
    }

    /// every code the program can raise is in the table
    #[test]
    fn codes_in_source_known() {
        for e in std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/src")).unwrap() {
            let p = e.unwrap().path();
            if p.extension().is_none_or(|x| x != "rs") {
                continue;
            }
            let s = std::fs::read_to_string(&p).unwrap();
            for (i, _) in s.match_indices("\"QC-E") {
                let code = &s[i + 1..(i + 8).min(s.len())];
                if code[4..].bytes().all(|b| b.is_ascii_digit()) {
                    assert!(find(code).is_some(), "{} in {} not in CODES", code, p.display());
                }
            }
        }
    }
}
