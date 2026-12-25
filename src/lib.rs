//! qc-wgs: sample quality from whole-genome sequencing in one pass.
//!
//! The counting modules work on raw BAM records (the bytes from `refID` on, without `block_size`)
//! or on FASTQ reads and need no other crate:
//! - [`flagstat`]: records by flag, like `samtools flagstat`
//! - [`qc`]: coverage, insert size, MAPQ, error rate, tags
//! - [`depth`]: coverage per fragment, regions and thresholds, like mosdepth
//! - [`readqc`]: read quality like FastQC, telomeres like TelSeq
//! - [`repeats`]: repeated and frequent reads, quality per tile
//! - [`fingerprint`]: alleles at common SNVs: fingerprint, ancestry, foreign DNA
//! - [`relate`]: compare samples, like Somalier
//!
//! With the feature `facts` (needs `serde_json`) comes [`facts`]: the counts as the JSON of
//! genome.bamqc.v1, e.g. [`facts::fingerprint_json`] and [`facts::readqc_json`].
//! With the feature `program` (default) come files, reports and the command line.

pub mod depth;
pub mod fingerprint;
pub mod flagstat;
pub mod qc;
pub mod readqc;
pub mod repeats;
pub mod sex;
pub mod relate;

pub use flagstat::{Counts, FlagStats};
pub use qc::{BamQc, ContigQc, HistSummary};
pub use readqc::{ReadCounter, ReadQc};

#[cfg(feature = "program")]
pub mod scan;
#[cfg(feature = "program")]
pub mod errors;
#[cfg(feature = "program")]
pub mod html;
#[cfg(feature = "program")]
pub mod mcp;
#[cfg(feature = "program")]
pub mod mosdepth;
#[cfg(feature = "facts")]
pub mod facts;
#[cfg(feature = "program")]
pub mod report;
#[cfg(feature = "program")]
pub mod runlog;
