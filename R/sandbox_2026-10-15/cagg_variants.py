"""For each run, dereplicate read prefixes (first P bases, high-quality part of R1) and compare abundant prefixes
to our Glomeribacter V4 sequences. Reports, per run, the best-matching abundant prefix (>= MINREADS copies)
with its identity to our dominant ASV1 and to each distinct V4.
Usage: python -I cagg_variants.py glom_v4.tsv runs.tsv fastq_dir"""
import sys, gzip, os, collections
P, MINREADS = 200, 20
asv = {}
for i, line in enumerate(open(sys.argv[1])):
    if i: f = line.rstrip("\n").split("\t"); asv[f[0]] = f[3]
uniq = {}
for k, v in asv.items(): uniq.setdefault(v, k)
def ident(a, b):
    best = 0
    for off in range(-2, 3):
        x = a[max(0, off):]; y = b[max(0, -off):]; n = min(len(x), len(y), P - 2)
        best = max(best, sum(p == q for p, q in zip(x[:n], y[:n])) / n)
    return best
runs = {}
for i, line in enumerate(open(sys.argv[2])):
    if i: f = line.rstrip("\n").split("\t"); runs[f[0]] = f[1]
summary = []; global_best = collections.Counter()
for run, alias in sorted(runs.items(), key=lambda x: x[1]):
    c = collections.Counter(); n = 0
    with gzip.open(os.path.join(sys.argv[3], run + "_1.fastq.gz"), "rt") as h:
        for j, l in enumerate(h):
            if j % 4 == 1: c[l.strip()[:P]] += 1; n += 1
    best = None
    for seq, cnt in c.items():
        if cnt < MINREADS: continue
        scores = {k: ident(seq, v) for v, k in uniq.items()}
        k = max(scores, key=scores.get)
        if best is None or scores[k] > best[0]: best = (scores[k], k, cnt, seq, scores["Glom_ASV1"])
    if best and best[0] >= 0.95:
        # reads within 2 mismatches of that best prefix
        close = sum(cnt for s, cnt in c.items() if sum(p != q for p, q in zip(s, best[3])) <= 2)
        summary.append((alias, run, n, best[1], best[0], best[4], close, 100 * close / n, best[3]))
        global_best[best[3]] += close
print("%-20s %-12s %6s  %-9s %9s %9s %7s %6s" % ("sample", "run", "reads", "closest", "id_closest", "id_ASV1", "n_reads", "pct"))
for r in sorted(summary, key=lambda x: -x[6]): print("%-20s %-12s %6d  %-9s %9.3f %9.3f %7d %5.1f%%" % r[:8])
print("\nDistinct CaGg-like V4 variants across runs (reads):")
variants = list(global_best.items())
for i, (s, cnt) in enumerate(sorted(variants, key=lambda x: -x[1])):
    scores = {k: round(ident(s, v), 3) for v, k in uniq.items()}
    print(f"  variant {i+1}: {cnt} reads | identity to our ASVs: {scores}")
    print(f"    {s}")
print("\nOur ASV1 V4 (first 200):\n   ", asv["Glom_ASV1"][:200])
