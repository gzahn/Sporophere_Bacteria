"""Search Lastovetsky et al. 2024 forward reads (16S V4, 515F-806R) for our Glomeribacter V4 sequences.
Usage: python -I match_v4.py glom_v4.tsv runs.tsv fastq_dir
Counts, per run: reads whose first K bases match each ASV V4 prefix exactly, and reads within <=3 mismatches
of the dominant ASV (Glom_ASV1). Also tallies the distinct near-CaGg read prefixes found."""
import sys, gzip, os, collections
K = 150
asv = {}
for i, line in enumerate(open(sys.argv[1])):
    if i == 0: continue
    f = line.rstrip("\n").split("\t"); asv[f[0]] = f[3]
pref = {k: v[:K] for k, v in asv.items()}
# which ASVs are identical in V4?
groups = collections.defaultdict(list)
for k, v in asv.items(): groups[v].append(k)
print("V4-distinct groups among our Glomeribacter ASVs:", [g for g in groups.values()])
ref = pref["Glom_ASV1"]
def ham(a, b): return sum(x != y for x, y in zip(a, b))
runs = {}
for i, line in enumerate(open(sys.argv[2])):
    if i == 0: continue
    f = line.rstrip("\n").split("\t"); runs[f[0]] = f[1]
primer_seen = collections.Counter(); near = collections.Counter(); rows = []
for run, alias in sorted(runs.items(), key=lambda x: x[1]):
    fq = os.path.join(sys.argv[3], run + "_1.fastq.gz")
    n = 0; exact = collections.Counter(); close = 0
    with gzip.open(fq, "rt") as h:
        for j, l in enumerate(h):
            if j % 4 != 1: continue
            s = l.strip(); n += 1
            if s.startswith("GTGCCAGC"): primer_seen["with_primer"] += 1; s = s[19:]
            p = s[:K]
            if len(p) < K: continue
            for k, v in pref.items():
                if p == v: exact[k] += 1
            d = ham(p, ref)
            if d <= 3: close += 1; near[(p, d)] += 1
    tot_exact = sum(exact.values())
    rows.append((alias, run, n, exact.get("Glom_ASV1", 0), tot_exact, close))
print("reads starting with 515F primer:", primer_seen["with_primer"])
print("%-22s %-12s %7s %9s %13s %10s %7s" % ("sample", "run", "reads", "ASV1_exact", "anyGlom_exact", "ASV1<=3mm", "pct"))
for r in rows:
    if r[4] or r[5]:
        print("%-22s %-12s %7d %9d %13d %10d %6.2f%%" % (r[0], r[1], r[2], r[3], r[4], r[5], 100 * r[5] / r[2]))
print("runs with >=10 near-ASV1 reads:", sum(r[5] >= 10 for r in rows), "of", len(rows))
print("\nMost common read prefixes within 3 mismatches of our ASV1 (mismatch count, reads):")
for (p, d), c in near.most_common(8): print(f"  d={d}  n={c}")
