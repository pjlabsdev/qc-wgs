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

## Repeated reads and tiles

FastQC follows the first 100,000 different sequences of a file. In a sorted BAM these all come
from one place. qc-wgs spreads its sample over the whole file: a hash of the sequence decides which
sequences are followed (up to 400,000 per read of a pair, with all their occurrences), and a hash
of the read name which reads are searched for frequent sequences (up to 200,000). The result does
not depend on the order of the reads. Sequences are compared by their first 50 bases, reads with N
there are left out. A sequence is called frequent from 0.1 % of the reads on. Files with fewer
different sequences are counted completely (`vollstaendig_gezaehlt`).

The quality per tile uses one read in 16 and compares each tile with all tiles in steps of 5
cycles. Lane and tile come from Illumina read names; for other names there is no such figure.

The ratings (`bewertung`) use the limits of FastQC 0.12. They are made for any kind of library, so a
warning on read lengths or GC content is common for whole genomes.

## Fingerprint

At each site the bases of both alleles are counted from reads that are placed, not duplicates, not
secondary and well mapped. Where both reads of a pair cover the site they are one molecule and count
once; if they disagree, neither counts (`QC_WGS_FRAGMENT_BASES=0`: every read on its own). From 10
bases on, the site gets a genotype if the counts are at least 100 times more likely under it than
under any other (1 % other bases at a homozygous site), so 3 of 26 bases stay open instead of being
called homozygous (`QC_WGS_GENOTYPE=0`: fixed limits). A site with a third allele stays open too.

Reads that also fit elsewhere (MAPQ below 20) do not count, but they are noticed: if they are more
than 15 % of the reads at a site, one of the two alleles may be missing among the rest, so the site
stays open. A file aligned to GRCh38 with ALT sequences, but by a program that does not know them as
such, loses alleles even without a trace at the single site, because the reads of one allele lie on
the ALT sequence with a high MAPQ. This shows at the places with an ALT or patch sequence as a whole
(`data/alt_regions_grch38.tsv`, 457 of the 12,721 sites): if at a fifth of them most reads fit
elsewhere, none of them counts. In such a file of HG002 (BGISEQ) 10 genotypes were wrong and are now
open. These sites are also left out of ancestry and foreign DNA (`QC_WGS_LOST_READS=0`: no check).

8
sites of the table never count, because their bases fit no genotype in seven GIAB samples and four
other people (`QC_WGS_ALL_SITES=1`: they do). The table was made for
GRCh38; for GRCh37 the same sites were lifted with the chain of Ensembl, 12,692 of them with one
place on GRCh37. Sites are named by their number in the table, so files of both assemblies can be
compared.

## Foreign DNA

A share `a` of foreign DNA shifts the alleles at sites where the two persons differ. For each `a`
the likelihood of the counted alleles is summed over the genotypes of both persons, weighted with
the allele frequencies; the reported share has the highest likelihood. The read error rate is
estimated from the bases that match neither allele; sites where the person carries a third allele
are left out, or its bases would pass for errors (`QC_WGS_THIRD_ALLELE=0`: they stay). The allele frequencies follow the ancestry
estimated from the same sites, which prevents a wrong share for samples far from the average. The person the foreign DNA comes
from gets an ancestry of its own: with one ancestry for both, foreign DNA from another group is
overestimated (5 % became 5.8 % for a person of EUR with DNA of a person of EAS). Ancestry of both
persons and share are improved in turn until the likelihood stays the same. This estimate is used,
and the ancestry of the foreign DNA is given (`herkunft_fremd`), when it raises the log-likelihood
by 20 or more; below that the estimate with one ancestry stays.

The 95 % range covers chance in the counted bases and 3 % of the share for errors of the model. Below about 5x it is wide, and a statement on foreign
DNA is marked as uncertain below 10x.

Relatives carry many of the same alleles, so their DNA is not seen in full: 20 % of a parent came out as
13 %. The share is therefore also estimated for a person who shares the alleles of a parent, a child or
a sibling (`verwandte`). If that raises the log-likelihood by 10 or more, this share is used; it needs
about 10 % foreign DNA. Below, the reads cannot tell (`moeglich`), and from 0.5 % on the report names both
shares: for DNA of a relative it is about twice as high. `QC_WGS_RELATIVES=0` leaves this out.

In samples that
were sequenced together a share below 1 % is common and need not come from the laboratory: reads can
be assigned to the wrong sample of the same run.

## Ancestry

The shares of five gnomAD groups (`afr`, `amr`, `eas`, `nfe`, `sas`) that explain the genotypes
best, from an expectation-maximisation over all autosomal sites. Each site counts with the likelihoods of its
three genotypes given the bases, so sites with one or two reads contribute too (`QC_WGS_ANCESTRY=0`: finished genotypes only). It is a similarity to these
groups, not a statement on descent.

## Sex

Coverage of X and Y relative to the autosomes, each as the usual coverage of its stretches of 100 kb:
the median, for Y the upper quartile, since more than half of Y is unknown sequence in the reference.
XX is X from 0.85 to 1.15 with Y up to 0.05, XY is X from 0.4 to 0.65 with Y from 0.35 to 0.65.
Everything else is reported as unclear, for example a missing or additional X or Y. The mean of Y does
not serve: repeats draw reads there in women too, about 6 to 9 % of the autosomes on GRCh38.

If the median of the autosomes is below half their mean, the file holds only parts of the genome, and no
sex is given. `QC_WGS_SEX=0` uses the means as before.
