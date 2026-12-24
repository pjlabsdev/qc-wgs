#!/usr/bin/env python3
"""Genotypes of the 1000 Genomes high-coverage release at the sites of the fingerprint table.

    pip install pysam
    fetch_genotypes.py data/sites_gnomad41.tsv OUT_FOLDER

Reads only the sites from the EBI server (no whole VCF is loaded) and writes samples.txt and one
table per stretch: contig, position, ref, alt, alternate alleles of every sample (0, 1, 2 or .).
Finished stretches are skipped when it is started again.
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import pysam

URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
    "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.%s.filtered.SNV_INDEL_SV_phased_panel%s.vcf.gz"
)


def stretches(sites):
    """Neighbouring sites are fetched together."""
    out = []
    for s in sites:
        if out and s[0] - out[-1][-1][0] < 20000:
            out[-1].append(s)
        else:
            out.append([s])
    return out


def fetch(job):
    contig, part, sites = job
    name = f"{contig}.{part}.tsv"
    if os.path.exists(name):
        return
    url = URL % (contig, ".v2" if contig == "chrX" else "")
    vcf, rows = None, []
    for group in stretches(sites):
        for attempt in range(8):
            try:
                if vcf is None:
                    vcf = pysam.TabixFile(url)
                    samples = list(vcf.header)[-1].split("\t")[9:]
                found = []
                for line in vcf.fetch(contig, group[0][0] - 1, group[-1][0]):
                    f = line.split("\t", 9)
                    if (int(f[1]), f[3], f[4]) in group:
                        gt = "".join("." if "." in x[:3] else str(x[:3].count("1")) for x in f[9].split("\t"))
                        found.append("\t".join([contig, f[1], f[3], f[4], gt]))
                rows += found
                break
            except (OSError, ValueError):
                vcf = None
                time.sleep(2 * (attempt + 1))
        else:
            sys.exit(f"{contig}:{group[0][0]} could not be read")
    with open("samples.txt", "w") as f:
        f.write("\n".join(samples) + "\n")
    with open(name + ".part", "w") as f:
        f.write("\n".join(rows) + "\n")
    os.replace(name + ".part", name)
    print(name, len(rows), "of", len(sites), flush=True)


def main():
    table, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    sites = {}
    with open(table) as f:
        for line in f:
            if not line.startswith("#"):
                c = line.split("\t")
                sites.setdefault(c[0], []).append((int(c[1]), c[2], c[3]))
    os.makedirs(out, exist_ok=True)
    os.chdir(out)
    jobs = [(c, i, s[i : i + 90]) for c, s in sites.items() for i in range(0, len(s), 90)]
    with ProcessPoolExecutor(12) as pool:
        list(pool.map(fetch, jobs))


if __name__ == "__main__":
    main()
