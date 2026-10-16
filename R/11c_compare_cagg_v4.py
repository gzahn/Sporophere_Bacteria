"""Compare our Ca. Glomeribacter (CaGg) V4 sequences with Lastovetsky et al. 2024 spore reads
(SRA PRJNA986508; forward reads start at the V4 region, 515F primer removed).

Usage (repo root):
  python3 -I R/11c_compare_cagg_v4.py output/stats/11_cagg_v4.tsv data/raw/lastovetsky2024_sra

For each run: (1) reads whose first 150 bp exactly match any of our CaGg V4 sequences;
(2) the most abundant read prefix (first 200 bp, >= 20 copies) closest to our CaGg V4
sequences, its identity (best of small offsets), and reads within 2 mismatches of it.
Runs whose closest abundant prefix is >= 95% identical are reported in detail.
"""
import sys, gzip, os, collections

P, K, MINREADS = 200, 150, 20
asv = {}
for i, line in enumerate(open(sys.argv[1])):
    if i:
        f = line.rstrip("\n").split("\t")
        asv[f[0]] = f[4]
uniq = {}
for k, v in asv.items():
    uniq.setdefault(v, k)
groups = collections.defaultdict(list)
for k, v in asv.items():
    groups[v].append(k)
print("V4-identical groups among our CaGg ASVs:", list(groups.values()))

def ident(a, b):
    best = 0.0
    for off in range(-2, 3):
        x, y = a[max(0, off):], b[max(0, -off):]
        n = min(len(x), len(y), P - 2)
        best = max(best, sum(p == q for p, q in zip(x[:n], y[:n])) / n)
    return best


runs = {}
for i, line in enumerate(open(os.path.join(sys.argv[2], "runs.tsv"))):
    if i:
        f = line.rstrip("\n").split("\t")
        runs[f[0]] = f[1]
prefixes = {k: v[:K] for k, v in asv.items()}
rows = []
for run, alias in sorted(runs.items(), key=lambda x: x[1]):
    c = collections.Counter()
    n = exact = 0
    with gzip.open(os.path.join(sys.argv[2], run + "_1.fastq.gz"), "rt") as h:
        for j, l in enumerate(h):
            if j % 4 != 1:
                continue
            s = l.strip()
            n += 1
            c[s[:P]] += 1
            if s[:K] in prefixes.values():
                exact += 1
    best = None
    for seq, cnt in c.items():
        if cnt < MINREADS:
            continue
        sc = {k: ident(seq, v) for v, k in uniq.items()}
        k = max(sc, key=sc.get)
        if best is None or sc[k] > best[0]:
            best = (sc[k], k, seq)
    close = sum(cnt for s, cnt in c.items() if best and sum(p != q for p, q in zip(s, best[2])) <= 2) if best else 0
    rows.append((alias, run, n, exact, best[0] if best else 0, best[1] if best else "-", close, best[2] if best else ""))
print("\nruns searched:", len(rows), "| runs with exact 150-bp matches to our CaGg V4:", sum(r[3] > 0 for r in rows))
print("\n%-20s %-12s %7s %6s %8s %-10s %8s %6s" % ("sample", "run", "reads", "exact", "best_id", "closest", "n_close", "pct"))
for r in sorted(rows, key=lambda x: -x[4]):
    if r[4] >= 0.95:
        print("%-20s %-12s %7d %6d %8.3f %-10s %8d %5.1f%%" % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], 100 * r[6] / r[2]))
        print("   variant:", r[7])
