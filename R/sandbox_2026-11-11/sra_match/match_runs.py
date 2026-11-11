"""Match SRA runs (PRJNA1276452) to project samples by sequence content (2026-11-11 sandbox).

The SRA sample labels do not fit the read counts recorded locally, so runs are assigned by content.
For each run, up to MAX_READS read pairs are scanned; a read starting with the 341F primer contributes
the 100 bases after the primer (R1 normally, R2 when the library is in reverse orientation). Counts per
100-bp prefix are compared with every reference sample's ASV-prefix profile (export_profiles.R) by
cosine similarity of relative abundances. Output: one row per run with the best and second-best
reference samples and their similarities.

Usage (from the repository root, with python3 -I):
  python3 -I R/sandbox_2026-11-11/sra_match/match_runs.py data/raw/sra_PRJNA1276452 \
      output/sandbox_2026-11-11/sra_match/reference_prefix_profiles.tsv \
      output/sandbox_2026-11-11/sra_match/run_matches.tsv
"""
import argparse
import csv
import gzip
import math
import os
import re
from collections import Counter, defaultdict
from multiprocessing import Pool

MAX_READS = 200_000
PRIMER = re.compile(r"^CCTACGG[ACGT]{2}GGC[AT]GCAG")   # 341F, CCTACGGGNGGCWGCAG (allows a G/N slip)
PLEN = 17
K = 100


def load_reference(path):
    prof = defaultdict(dict)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            prof[row["sample_id"]][row["prefix"]] = float(row["count"])
    ref = {}
    for s, d in prof.items():
        tot = sum(d.values())
        v = {k: c / tot for k, c in d.items()}
        ref[s] = (v, math.sqrt(sum(x * x for x in v.values())))
    return ref


def read_seqs(path):
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip()
            fh.readline(); fh.readline()
            yield s


def profile_run(args):
    run, d, prefixes = args
    c = Counter()
    n = hits = rev = 0
    for s1, s2 in zip(read_seqs(os.path.join(d, f"{run}_1.fastq.gz")), read_seqs(os.path.join(d, f"{run}_2.fastq.gz"))):
        n += 1
        if n > MAX_READS:
            break
        s = None
        if PRIMER.match(s1):
            s = s1
        elif PRIMER.match(s2):
            s, rev = s2, rev + 1
        if s is None or len(s) < PLEN + K:
            continue
        p = s[PLEN:PLEN + K]
        if p in prefixes:
            c[p] += 1
            hits += 1
    return run, min(n, MAX_READS), hits, rev, c


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fastq_dir")
    ap.add_argument("reference_tsv")
    ap.add_argument("out_tsv")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--counts_out", default=None, help="optional long TSV of per-run prefix counts")
    a = ap.parse_args()
    ref = load_reference(a.reference_tsv)
    prefixes = set().union(*[set(v) for v, _ in ref.values()])
    runs = sorted(f[:-11] for f in os.listdir(a.fastq_dir) if f.endswith("_1.fastq.gz"))
    with Pool(a.threads) as pool:
        res = pool.map(profile_run, [(r, a.fastq_dir, prefixes) for r in runs])
    if a.counts_out:
        with open(a.counts_out, "w", newline="") as fc:
            wc = csv.writer(fc, delimiter="\t"); wc.writerow(["run", "prefix", "count"])
            for run, _, _, _, c in res:
                for k, x in c.items():
                    wc.writerow([run, k, x])
    with open(a.out_tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["run", "reads_scanned", "reads_matched", "reads_from_R2", "best", "best_cos", "second", "second_cos"])
        for run, n, hits, rev, c in res:
            tot = sum(c.values())
            if not tot:
                w.writerow([run, n, hits, rev, "", "", "", ""])
                continue
            q = {k: x / tot for k, x in c.items()}
            qn = math.sqrt(sum(x * x for x in q.values()))
            sims = sorted(((sum(q[k] * v.get(k, 0.0) for k in q) / (qn * vn), s) for s, (v, vn) in ref.items()), reverse=True)
            w.writerow([run, n, hits, rev, sims[0][1], f"{sims[0][0]:.4f}", sims[1][1], f"{sims[1][0]:.4f}"])


if __name__ == "__main__":
    main()
