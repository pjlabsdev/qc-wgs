#!/usr/bin/env python3
"""Indexes of the whole genomes of the 1000 Genomes Project, for `qc-wgs-validate sex`.

    fetch_indexes.py OUT_FOLDER

Writes grch38/SAMPLE.crai (2,504 people at 30x) and grch37/SAMPLE.bai (the low-coverage files of
phase 3). An index tells how many reads lie where, without loading the reads.
"""
import http.client
import os
import re
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = "https://1000genomes.s3.amazonaws.com/"
HIGH = "1000G_2504_high_coverage/"


def get(path):
    for attempt in range(6):
        try:
            with urllib.request.urlopen(BASE + path, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
        except (OSError, http.client.HTTPException):
            pass
        time.sleep(2 * (attempt + 1))
    sys.exit(f"{path} could not be loaded")


def save(job):
    path, out = job
    if os.path.exists(out):
        return
    if path is None:
        return
    data = get(path)
    if data:
        with open(out + ".part", "wb") as f:
            f.write(data)
        os.replace(out + ".part", out)


def low_coverage(sample):
    listing = get(f"?list-type=2&prefix=phase3/data/{sample}/alignment/{sample}.mapped") or b""
    found = re.search(rb"<Key>([^<]*\.bam\.bai)<", listing)
    return found and found.group(1).decode()


def main():
    out = sys.argv[1]
    for folder in ("grch38", "grch37"):
        os.makedirs(os.path.join(out, folder), exist_ok=True)
    index = get(HIGH + "1000G_2504_high_coverage.sequence.index").decode()
    runs = dict(re.findall(r"(?m)^\S*/(ERR\d+)/(\w+)\.final\.cram\t", index))
    samples = {s: r for r, s in runs.items()}
    with ThreadPoolExecutor(16) as pool:
        list(pool.map(save, [(f"{HIGH}data/{r}/{s}.final.cram.crai", f"{out}/grch38/{s}.crai") for s, r in samples.items()]))
        names = sorted(samples)
        list(pool.map(save, zip(pool.map(low_coverage, names), [f"{out}/grch37/{s}.bai" for s in names])))


main()
