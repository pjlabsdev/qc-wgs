# Relatedness

```
qc-wgs relate A.json B.json [C.json ...] --out PREFIX
```

Compares every pair of samples from the fingerprints in their `PREFIX.json`; the reads are not
needed again. Fingerprints of files on GRCh38 and GRCh37 can be compared with each other.

`PREFIX.relate.tsv` and `PREFIX.relate.json` (schema `genome.relate.v1`) hold per pair:

| Column | Meaning |
|---|---|
| `relatedness` | (shared heterozygous sites - 2 x sites with opposite homozygotes) / heterozygous sites of the sample that has fewer |
| `relation` | `same`, `parent-child`, `siblings`, `second-degree`, `unrelated`, or `unknown` below 1,000 common sites or with more than 5 % foreign DNA in a sample |
| `sites` | autosomal sites with a genotype in both |
| `ibs0`, `ibs2` | sites with opposite homozygotes, with the same genotype |
| `shared_hets`, `hets_a`, `hets_b` | heterozygous in both, in A, in B |

Limits of the relatedness: above 0.7071 the same person (or identical twins), above 0.3536 first
degree, above 0.1768 second degree. In the first degree, fewer than 1 % sites with opposite
homozygotes mean parent and child, else siblings. Two different populations in a pair lower the
value; relatives of the third degree and beyond count as unrelated.

Foreign DNA looks like shared alleles: a sample with 20 % of a stranger passes for a sibling of that
stranger. From 5 % foreign DNA in one of the two samples on, `relation` is therefore only `same` or
`unknown` (`QC_WGS_RELATE_FOREIGN=0`: as if there were none). The share of each sample is in
`PREFIX.relate.json` under `foreign`.
