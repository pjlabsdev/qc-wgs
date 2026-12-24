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
| `relation` | `same`, `parent-child`, `siblings`, `second-degree`, `unrelated`, or `unknown` below 1,000 common sites |
| `sites` | autosomal sites with a genotype in both |
| `ibs0`, `ibs2` | sites with opposite homozygotes, with the same genotype |
| `shared_hets`, `hets_a`, `hets_b` | heterozygous in both, in A, in B |

Limits of the relatedness: above 0.7071 the same person (or identical twins), above 0.3536 first
degree, above 0.1768 second degree. In the first degree, fewer than 1 % sites with opposite
homozygotes mean parent and child, else siblings. Two different populations in a pair lower the
value; relatives of the third degree and beyond count as unrelated.
