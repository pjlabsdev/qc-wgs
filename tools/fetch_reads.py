#!/usr/bin/env python3
"""Reads over the sites of the fingerprint table from a CRAM or BAM, local or by URL.

    pip install pysam
    fetch_reads.py data/sites_gnomad41.tsv IN.cram REFERENCE.fa OUT.bam

Fetches only the sites, so a 1000 Genomes CRAM does not have to be loaded as a whole. The output
is sorted by position; a read over two sites is written once.
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import pysam

STRETCH = 60


def fetch(job):
    number, source, reference, out, sites = job
    name = f"{out}.{number:04}.bam"
    if os.path.exists(name):
        return name
    for attempt in range(8):
        try:
            seen = set()
            with pysam.AlignmentFile(source, reference_filename=reference) as f:
                with pysam.AlignmentFile(name + ".part", "wb", template=f) as o:
                    for contig, pos in sites:
                        for r in f.fetch(contig, pos - 1, pos):
                            key = (r.query_name, r.flag, r.reference_start)
                            if key not in seen:
                                seen.add(key)
                                o.write(r)
            os.replace(name + ".part", name)
            return name
        except (OSError, ValueError):
            time.sleep(2 * (attempt + 1))
    sys.exit(f"{source}: {sites[0]} could not be read")


def main():
    table, source, reference, out = sys.argv[1:5]
    sites = []
    with open(table) as f:
        for line in f:
            if not line.startswith("#"):
                c = line.split("\t")
                sites.append((c[0], int(c[1])))
    jobs = [(i, source, reference, out, sites[i : i + STRETCH]) for i in range(0, len(sites), STRETCH)]
    with ProcessPoolExecutor(12) as pool:
        parts = list(pool.map(fetch, jobs))
    pysam.cat("-o", out + ".cat", *parts)
    pysam.sort("-o", out, out + ".cat")
    pysam.index(out)
    for p in parts + [out + ".cat"]:
        os.remove(p)


if __name__ == "__main__":
    main()
