//! Cohort tallies and genotype / classification labels.

/// Genotype label as a compact byte tag (matches Go `genotypeKind`).
pub type Genotype = u8;

/// Classification label as a compact byte tag (matches Go `classKind`).
pub type Classification = u8;

pub const GENOTYPE_HET: Genotype = 0;
pub const GENOTYPE_HOM: Genotype = 1;

pub const CLASS_IGNORE: Classification = 0;
pub const CLASS_CONFOUNDING: Classification = 1;
pub const CLASS_NON_CONFOUNDING: Classification = 2;
pub const CLASS_AMBIGUOUS: Classification = 3;

/// Exact genotype string bytes accepted by the parser.
pub const GENOTYPE_HET_BYTES: &[u8] = b"het";
pub const GENOTYPE_HOM_BYTES: &[u8] = b"hom";

/// Exact classification string bytes accepted by the parser.
pub const CLASS_IGNORE_BYTES: &[u8] = b"ignore";
pub const CLASS_CONFOUNDING_BYTES: &[u8] = b"confounding";
pub const CLASS_NON_CONFOUNDING_BYTES: &[u8] = b"non-confounding";
pub const CLASS_AMBIGUOUS_BYTES: &[u8] = b"ambiguous";

/// Cohort-wide counts for one CpG key.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CohortStats {
    pub count: u32,
    pub het: u32,
    pub hom: u32,
    pub ignore: u32,
    pub confounding: u32,
    pub non_confounding: u32,
    pub ambiguous: u32,
    pub hom_created: u32,
    pub de_novo: u32,
    pub offset_cpg: u32,
}

impl CohortStats {
    /// Sum another site's tallies into this one (row-additive merge).
    #[inline]
    pub(crate) fn merge_from(&mut self, other: &Self) {
        self.count += other.count;
        self.het += other.het;
        self.hom += other.hom;
        self.ignore += other.ignore;
        self.confounding += other.confounding;
        self.non_confounding += other.non_confounding;
        self.ambiguous += other.ambiguous;
        self.hom_created += other.hom_created;
        self.de_novo += other.de_novo;
        self.offset_cpg += other.offset_cpg;
    }

    /// Increment `count` only (3-column BED rows).
    #[inline]
    pub fn add_count(&mut self) {
        self.count += 1;
    }

    /// Increment genotype and classification counters for one observation.
    /// Boolean tallies stay zero. Returns `Ok(())` only for known labels.
    pub fn add(&mut self, genotype: Genotype, class: Classification) -> Result<(), ()> {
        self.add_full(genotype, class, false, false, false)
    }

    /// Methylfix observation: genotype, classification, and boolean columns.
    #[inline]
    pub(crate) fn add_full(
        &mut self,
        genotype: Genotype,
        class: Classification,
        hom_created: bool,
        de_novo: bool,
        offset_cpg: bool,
    ) -> Result<(), ()> {
        match genotype {
            GENOTYPE_HET => self.het += 1,
            GENOTYPE_HOM => self.hom += 1,
            _ => return Err(()),
        }
        match class {
            CLASS_IGNORE => self.ignore += 1,
            CLASS_CONFOUNDING => self.confounding += 1,
            CLASS_NON_CONFOUNDING => self.non_confounding += 1,
            CLASS_AMBIGUOUS => self.ambiguous += 1,
            _ => return Err(()),
        }
        self.count += 1;
        if hom_created {
            self.hom_created += 1;
        }
        if de_novo {
            self.de_novo += 1;
        }
        if offset_cpg {
            self.offset_cpg += 1;
        }
        Ok(())
    }
}
