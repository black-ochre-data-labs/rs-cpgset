//! Cohort CpG index library (port of Go `internal/cpgindex`).

pub mod chrom;
pub mod chrom_sort;
pub mod error;
pub mod fofn;
pub mod index;
pub mod io;
pub mod parse;
pub mod stats;
pub mod write;

pub use chrom::ChromInterner;
pub use error::{Error, Result};
pub use fofn::read_fofn;
pub use index::{CpgKey, FileProgress, Index, SiteKey};
pub use io::{open_input, open_output, Input, Output};
pub use stats::{
    Classification, CohortStats, Genotype, CLASS_AMBIGUOUS, CLASS_CONFOUNDING, CLASS_IGNORE,
    CLASS_NON_CONFOUNDING, GENOTYPE_HET, GENOTYPE_HOM,
};
