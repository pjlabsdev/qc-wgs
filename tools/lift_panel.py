"""Lift the panel sites from GRCh38 to GRCh37 and check every allele against the GRCh37 sequence.

  lift_panel.py sites_gnomad41.tsv grch38_to_grch37.over.chain.gz OUT.tsv GRCH37.fa

OUT: contig, position on GRCh38, contig and position on GRCh37 (from 1), "+" or "-" for the strand.
Sites are left out when they do not lift, change the contig, or when neither allele is the base of
GRCh37 there (after turning to the other strand for "-")."""
import bisect, gzip, sys
import pysam
panel, chain, out, fasta = sys.argv[1:5]
blocks = {}
with gzip.open(chain, 'rt') as f:
    for l in f:
        w = l.split()
        if not w: continue
        if w[0] == 'chain':
            score, tn, qn, qs, strand = int(w[1]), w[2], w[7], int(w[8]), w[9]
            t, q = int(w[5]), int(w[10])
            lst = blocks.setdefault(tn, [])
        else:
            n = int(w[0]); lst.append((t, t + n, q, qn, strand, qs, score))
            if len(w) == 3: t += n + int(w[1]); q += n + int(w[2])
fa = pysam.FastaFile(fasta)
comp = dict(zip('ACGT', 'TGCA'))
n = kept = flipped = swapped = 0
by = {}
rows = []
for l in open(panel):
    if l[0] == '#': continue
    c, p, r, a = l.split('\t')[:4]; p = int(p) - 1; n += 1
    hit = [b for b in blocks.get(c, []) if b[0] <= p < b[1]]
    if not hit: continue
    b = max(hit, key=lambda b: b[6])
    q = b[2] + p - b[0]
    if b[4] == '-': q = b[5] - 1 - q
    if b[3].replace('chr', '') != c.replace('chr', ''): continue
    rows.append((c, p, r, a, b[3].replace('chr', ''), q, b[4]))
seq = {}
with open(out, 'w') as o:
    o.write('#contig\tpos_grch38\tcontig_grch37\tpos_grch37\tstrand\n')
    for c, p, r, a, qc, q, s in rows:
        if qc not in seq: seq = {qc: fa.fetch(qc)}
        base = seq[qc][q].upper()
        if s == '-': base = comp.get(base, base); flipped += 1
        if base not in (r, a): continue
        swapped += base == a
        kept += 1
        o.write(f'{c}\t{p+1}\t{qc}\t{q+1}\t{s}\n')
print(f'{n} sites, {kept} kept, {flipped} on the other strand, {swapped} where GRCh37 has the alternative allele')
