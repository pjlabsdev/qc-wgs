# Method

One pass over the file feeds all counters. Each stands for one tool; none of these tools is used
or needed.

| Figure | As in | How |
|---|---|---|
| records by kind | samtools flagstat | flags of every record |
| coverage per read | samtools depth | aligned bases of records that are neither unplaced, secondary, failed nor duplicates |
| coverage per fragment | mosdepth | the same records; positions that both reads of a pair cover count once |
| read quality | FastQC | quality, bases, N and GC per cycle of all primary reads in the direction of sequencing |
| telomere length | TelSeq | reads with at least 7 repeats of TTAGGG, relative to reads of the same GC content |
| fingerprint, relatedness | Somalier | alleles at 12,721 common SNVs of gnomAD v4.1 |
| foreign DNA | VerifyBamID | see below |

## Fingerprint

At each site the bases of both alleles are counted from reads that are placed, not duplicates, not
secondary and well mapped. From 10 reads on, the site gets a genotype. The table was made for
GRCh38; for GRCh37 the same sites were lifted with the chain of Ensembl, 12,692 of them with one
place on GRCh37. Sites are named by their number in the table, so files of both assemblies can be
compared.

## Foreign DNA

A share `a` of foreign DNA shifts the alleles at sites where the two persons differ. For each `a`
the likelihood of the counted alleles is summed over the genotypes of both persons, weighted with
the allele frequencies; the reported share has the highest likelihood. The read error rate is
estimated from the bases that match neither allele. The allele frequencies follow the ancestry
estimated from the same sites, which prevents a wrong share for samples far from the average.

## Ancestry

The shares of five gnomAD groups (`afr`, `amr`, `eas`, `nfe`, `sas`) that explain the genotypes
best, from an expectation-maximisation over all autosomal sites. It is a similarity to these
groups, not a statement on descent.

## Sex

Coverage of X and Y relative to the autosomes: XX with X near 1 and Y near 0, XY with both near
0.5. Everything else is reported as unclear.
