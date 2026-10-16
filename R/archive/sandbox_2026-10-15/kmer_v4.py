"""Offset-independent search: flag reads sharing >= MINK 25-mers with any of our Glomeribacter V4 sequences,
then compute best ungapped identity of the read to each ASV over the overlapping 240 bp (scanning small offsets).
Usage: python -I kmer_v4.py glom_v4.tsv runs.tsv fastq_dir"""
import sys, gzip, os, collections
K, MINK, L = 25, 5, 240
asv = {}
for i, line in enumerate(open(sys.argv[1])):
    if i: f = line.rstrip("\n").split("\t"); asv[f[0]] = f[3]
uniq = {}
for k, v in asv.items(): uniq.setdefault(v, k)          # one representative per distinct V4
kset = collections.defaultdict(set)
for v, k in uniq.items():
    for i in range(len(v) - K + 1): kset[v[i:i+K]].add(k)
def best_ident(read):
    best = (0, None)
    for v, k in uniq.items():
        for off in range(-3, 4):
            a = read[max(0, off):]; b = v[max(0, -off):]
            n = min(len(a), len(b), L)
            if n < 200: continue
            idn = sum(x == y for x, y in zip(a[:n], b[:n])) / n
            if idn > best[0]: best = (idn, k)
    return best
runs = {}
for i, line in enumerate(open(sys.argv[2])):
    if i: f = line.rstrip("\n").split("\t"); runs[f[0]] = f[1]
allhits = collections.Counter(); rows = []
for run, alias in sorted(runs.items(), key=lambda x: x[1]):
    n = 0; hits = collections.Counter(); ids = []
    with gzip.open(os.path.join(sys.argv[3], run + "_1.fastq.gz"), "rt") as h:
        for j, l in enumerate(h):
            if j % 4 != 1: continue
            s = l.strip(); n += 1
            c = sum(1 for i in range(0, len(s) - K + 1, 5) if s[i:i+K] in kset)
            if c >= MINK:
                idn, k = best_ident(s); ids.append(idn); hits[k] += 1
                allhits[(k, round(idn, 3))] += 1
    if ids:
        rows.append((alias, run, n, len(ids), 100 * len(ids) / n, max(ids), sum(i >= 0.99 for i in ids), sum(i == 1.0 for i in ids), dict(hits)))
print("%-20s %-12s %6s %6s %6s %8s %8s %8s  closest ASV" % ("sample", "run", "reads", "hits", "pct", "max_id", ">=99%", "100%"))
for r in sorted(rows, key=lambda x: -x[3]):
    print("%-20s %-12s %6d %6d %5.1f%% %8.3f %8d %8d  %s" % r)
print("\nRuns with any CaGg-like reads:", len(rows), "of", len(runs))
print("Identity distribution of all CaGg-like reads (closest ASV, identity: reads), top 12:")
for (k, idn), c in allhits.most_common(12): print(f"  {k}  {idn:.3f}: {c}")
