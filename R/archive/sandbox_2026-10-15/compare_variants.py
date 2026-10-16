"""Compare the most CaGg-like abundant read prefixes in selected Lastovetsky et al. 2024 spores with our
Glomeribacter V4 sequences (identity over 198 bp, small offsets). Run from repo root:
python -I R/sandbox_2026-10-15/compare_variants.py R/sandbox_2026-10-15/glom_v4.tsv data/raw/lastovetsky2024_sra"""
import sys, gzip, os, collections
P = 200
asv = {}
for i, line in enumerate(open(sys.argv[1])):
    if i: f = line.rstrip("\n").split("\t"); asv[f[0]] = f[3][:P]
def ident(a, b):
    return max(sum(p == q for p, q in zip(a[max(0, o):][:P-2], b[max(0, -o):][:P-2])) / (P-2) for o in range(-2, 3))
for run, name in [("SRR24992583", "705_P30_2"), ("SRR24992596", "605_P45_1"), ("SRR24992566", "807_P45_9"), ("SRR24992555", "T2_100_13")]:
    c = collections.Counter(); n = 0
    with gzip.open(os.path.join(sys.argv[2], run + "_1.fastq.gz"), "rt") as h:
        for j, l in enumerate(h):
            if j % 4 == 1: c[l.strip()[:P]] += 1; n += 1
    cand = [(max((ident(s, v), k) for k, v in asv.items()), s, cnt) for s, cnt in c.most_common(300)]
    print(f"== {name} ({n} reads)")
    for (idn, k), s, cnt in sorted(cand, reverse=True)[:2]:
        print(f"   {cnt} reads; best = {k} at {idn:.3f}; vs ASV1 {ident(s, asv['Glom_ASV1']):.3f}; vs ASV8 {ident(s, asv['Glom_ASV8']):.3f}")
