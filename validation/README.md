# Validation

`qc-wgs-validate` measures qc-wgs against truth that does not come from the tools it replaces. It
writes every number that README, report and pull requests use to `validation/results`.

## 1000 Genomes: relatives and ancestry

Truth is the pedigree of the 1000 Genomes Project, with the population group each person was
sampled in. Genotypes come from the high-coverage release (3,202 people, GRCh38).

```
pip install pysam
python3 tools/fetch_genotypes.py data/sites_gnomad41.tsv genotypes
curl -O https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt
cargo run --release --bin qc-wgs-validate -- thousand-genomes genotypes 20130606_g1k_3202_samples_ped_population.txt validation/results
```

| File | Content |
|---|---|
| `thousand_genomes.tsv` | summary: what the pedigree says, what qc-wgs called, how many |
| `thousand_genomes_pairs.tsv` | every pair related by pedigree or by call, with its relatedness |
| `thousand_genomes_ancestry.tsv` | the five shares of every person |

What to keep in mind:

- The pedigree lists only relatives that were known when people were sampled. Pairs called as first
  degree that it does not list are counted as they are, and no attempt is made to explain them away.
- The allele frequencies in the site table are from gnomAD, which contains people of the 1000
  Genomes Project. The ancestry result is therefore not fully independent.
- People of the group AMR have ancestors from several continents, so a largest share other than
  `amr` is no error of the method.
- Genotypes stand in for reads here. Coverage, foreign DNA and the reading of files are not tested
  by this measurement.
