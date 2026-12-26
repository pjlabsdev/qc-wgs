//! Compare samples by their genotypes at the fingerprint sites, like `somalier relate`: same
//! person, parent and child, siblings, more distant relatives or unrelated.
//!
//! For two samples the autosomal sites called in both are counted: `ibs0` (opposite homozygotes),
//! `ibs2` (same genotype) and shared heterozygotes. The relatedness is
//! `(shared_het - 2 * ibs0) / min(het_a, het_b)` as in Somalier (KING-robust between families,
//! times two): 1 for the same person, 0.5 for first degree, 0.25 for second degree, 0 or below for
//! unrelated samples. A parent and a child always share one allele, so opposite homozygotes only
//! come from errors; siblings share none at a quarter of the sites. That tells the two apart.

/// Autosomal genotypes of one sample as bit sets.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Genotypes {
    hom_ref: Vec<u64>,
    het: Vec<u64>,
    hom_alt: Vec<u64>,
    pub called: u32,
    pub hets: u32,
}

impl Genotypes {
    /// From the genotype string in panel order (`0`, `1`, `2`, `.`); `autosomal(i)` selects sites.
    pub fn parse(gt: &str, autosomal: impl Fn(usize) -> bool) -> Self {
        let n = gt.len().div_ceil(64);
        let mut g = Genotypes { hom_ref: vec![0; n], het: vec![0; n], hom_alt: vec![0; n], called: 0, hets: 0 };
        for (i, b) in gt.bytes().enumerate() {
            let set = match b {
                b'0' => &mut g.hom_ref,
                b'1' => &mut g.het,
                b'2' => &mut g.hom_alt,
                _ => continue,
            };
            if !autosomal(i) {
                continue;
            }
            set[i / 64] |= 1 << (i % 64);
            g.called += 1;
            g.hets += (b == b'1') as u32;
        }
        g
    }
}

/// Which relation the numbers fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relation {
    /// The same person or identical twins.
    Same,
    ParentChild,
    Siblings,
    /// Grandparent, half sibling, uncle or aunt.
    SecondDegree,
    Unrelated,
    /// Too few sites in common.
    Unknown,
}

impl Relation {
    pub fn key(self) -> &'static str {
        match self {
            Relation::Same => "same",
            Relation::ParentChild => "parent-child",
            Relation::Siblings => "siblings",
            Relation::SecondDegree => "second-degree",
            Relation::Unrelated => "unrelated",
            Relation::Unknown => "unknown",
        }
    }
}

/// Fewest common sites for a statement.
pub const MIN_SITES: u32 = 1000;

#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub sites: u32,
    pub ibs0: u32,
    pub ibs2: u32,
    pub shared_hets: u32,
    pub hets_a: u32,
    pub hets_b: u32,
    pub relatedness: f64,
    pub relation: Relation,
}

/// Counts and relation of two samples.
pub fn compare(a: &Genotypes, b: &Genotypes) -> Pair {
    let (mut sites, mut ibs0, mut ibs2, mut shared, mut ha, mut hb) = (0, 0, 0, 0, 0, 0);
    for i in 0..a.het.len().min(b.het.len()) {
        let (r1, h1, x1) = (a.hom_ref[i], a.het[i], a.hom_alt[i]);
        let (r2, h2, x2) = (b.hom_ref[i], b.het[i], b.hom_alt[i]);
        let both = (r1 | h1 | x1) & (r2 | h2 | x2);
        sites += both.count_ones();
        ibs0 += ((r1 & x2) | (x1 & r2)).count_ones();
        shared += (h1 & h2).count_ones();
        ibs2 += ((r1 & r2) | (h1 & h2) | (x1 & x2)).count_ones();
        ha += (h1 & both).count_ones();
        hb += (h2 & both).count_ones();
    }
    let least = ha.min(hb);
    let relatedness = if least == 0 { 0.0 } else { (shared as f64 - 2.0 * ibs0 as f64) / least as f64 };
    let relation = if sites < MIN_SITES || least == 0 {
        Relation::Unknown
    } else {
        classify(relatedness, ibs0 as f64 / sites as f64)
    };
    Pair { sites, ibs0, ibs2, shared_hets: shared, hets_a: ha, hets_b: hb, relatedness, relation }
}

/// The limits lie at the geometric middle between two degrees, as KING sets them; `ibs0` is the
/// share of opposite homozygotes among the common sites.
fn classify(r: f64, ibs0: f64) -> Relation {
    const FIRST: f64 = std::f64::consts::FRAC_1_SQRT_2;
    if r > FIRST {
        Relation::Same
    } else if r > FIRST / 2.0 {
        if ibs0 < 0.01 { Relation::ParentChild } else { Relation::Siblings }
    } else if r > FIRST / 4.0 {
        Relation::SecondDegree
    } else {
        Relation::Unrelated
    }
}

/// From this share of foreign DNA in one of the samples on, only "the same person" is said.
pub const MAX_FOREIGN: f64 = 0.05;

/// The relation, given the larger share of foreign DNA in the two samples. Foreign alleles look like
/// shared ones: a sample with 20 % of a stranger passes for the sibling of that stranger (60 of 60
/// mixtures), with 10 % for a second-degree relative at worst; with 5 % the relatedness stays below 0.03.
pub fn with_foreign(relation: Relation, foreign: f64) -> Relation {
    if foreign > MAX_FOREIGN && relation != Relation::Same { Relation::Unknown } else { relation }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn foreign_dna_makes_no_relatives() {
        assert_eq!(with_foreign(Relation::Siblings, 0.2), Relation::Unknown);
        assert_eq!(with_foreign(Relation::Same, 0.2), Relation::Same);
        assert_eq!(with_foreign(Relation::ParentChild, 0.01), Relation::ParentChild);
    }

    #[test]
    fn family_from_simulated_genotypes() {
        let mut x = 88172645463325252u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let n = 6000;
        let mut person = || -> Vec<(u8, u8)> { (0..n).map(|_| ((rnd() >> 20 & 1) as u8, (rnd() >> 20 & 1) as u8)).collect() };
        let (mother, father, other) = (person(), person(), person());
        let mut y = 777767777u64;
        let mut child = |a: &[(u8, u8)], b: &[(u8, u8)]| -> Vec<(u8, u8)> {
            let mut pick = |p: (u8, u8)| {
                y ^= y << 13;
                y ^= y >> 7;
                y ^= y << 17;
                if y >> 20 & 1 == 0 { p.0 } else { p.1 }
            };
            a.iter().zip(b).map(|(&a, &b)| (pick(a), pick(b))).collect()
        };
        let (c1, c2) = (child(&mother, &father), child(&mother, &father));
        let grandchild = child(&c1, &other);
        let g = |p: &[(u8, u8)]| Genotypes::parse(&p.iter().map(|a| (b'0' + a.0 + a.1) as char).collect::<String>(), |_| true);
        let rel = |a: &[(u8, u8)], b: &[(u8, u8)]| compare(&g(a), &g(b)).relation;
        assert_eq!(rel(&c1, &c1), Relation::Same);
        assert_eq!(rel(&c1, &mother), Relation::ParentChild);
        assert_eq!(rel(&c1, &c2), Relation::Siblings);
        assert_eq!(rel(&mother, &grandchild), Relation::SecondDegree);
        assert_eq!(rel(&mother, &father), Relation::Unrelated);
        assert_eq!(compare(&g(&c1[..500]), &g(&c1[..500])).relation, Relation::Unknown);
    }
}
