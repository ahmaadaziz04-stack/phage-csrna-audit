#!/usr/bin/env python3
"""Try several linkage thresholds and report what each would produce.

Usage:  cluster_sweep.py INTERGENIC.fna HITSDIR [OUTDIR MIN_IDENT MIN_ALN MIN_COV]

With three arguments it only reports: for each candidate threshold set,
the number of clusters, the median size and — the number that matters —
the size of the largest connected component. Single linkage chains, so
at this scale a permissive threshold collapses most of the data into one
component, and a cluster of half the dataset is not a family.

With six arguments it writes the clusters for that one threshold set.

Region lengths come from the names (ACC_start_end), so coverage can be
applied to BLAST output that did not record qlen and slen.
"""
import glob
import os
import sys
from collections import defaultdict

MIN_GENOMES = 4

SWEEP = [
    # (identity, aligned bp, coverage of the shorter region)
    (60.0, 40, 0.0),      # what Pass A used
    (70.0, 50, 0.0),
    (80.0, 50, 0.0),
    (60.0, 40, 0.5),
    (70.0, 50, 0.5),
    (80.0, 50, 0.5),
    (80.0, 50, 0.7),
    (90.0, 50, 0.7),
]


def length_of(name):
    try:
        parts = name.rsplit("_", 2)
        return int(parts[2]) - int(parts[1])
    except (IndexError, ValueError):
        return 0


def genome_of(name):
    return name.rsplit("_", 2)[0]


class Union:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:
            self.parent[x], x = root, self.parent[x]
        return root

    def join(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def read_names(path):
    names = []
    for line in open(path):
        if line.startswith(">"):
            names.append(line[1:].strip())
    return names


def load_hits(hitsdir):
    """Yield (q, s, pident, alnlen) once, so the files are read a single time."""
    for path in sorted(glob.glob(os.path.join(hitsdir, "*.tsv"))):
        with open(path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                try:
                    yield parts[0], parts[1], float(parts[2]), int(parts[3])
                except ValueError:
                    continue


def build(hits, names, min_ident, min_aln, min_cov):
    lens = {n: length_of(n) for n in names}
    uf = Union()
    used = 0
    for q, s, pid, aln in hits:
        if q == s or pid < min_ident or aln < min_aln:
            continue
        if genome_of(q) == genome_of(s):
            continue
        if min_cov > 0.0:
            shorter = min(lens.get(q, 0), lens.get(s, 0))
            if shorter <= 0 or aln < min_cov * shorter:
                continue
        uf.join(q, s)
        used += 1
    groups = defaultdict(list)
    for n in names:
        if n in uf.parent:
            groups[uf.find(n)].append(n)
    return groups, used


def summarise(groups, names, used, label):
    kept = [m for m in groups.values()
            if len({genome_of(x) for x in m}) >= MIN_GENOMES]
    sizes = sorted(len(m) for m in kept)
    biggest = max((len(m) for m in groups.values()), default=0)
    med = sizes[len(sizes) // 2] if sizes else 0
    deep = sum(1 for s in sizes if s >= 20)
    print(f"{label:<22} joins={used:>11,}  clusters={len(kept):>7,}  median={med:>4}  "
          f">=20seq={deep:>6,}  LARGEST={biggest:>8,} "
          f"({100.0 * biggest / max(len(names), 1):>5.1f}% of all regions)", flush=True)
    return kept


def main():
    src, hitsdir = sys.argv[1], sys.argv[2]
    names = read_names(src)
    print(f"{len(names):,} regions", flush=True)

    if len(sys.argv) <= 3:
        # Stream the hit files once per threshold rather than holding
        # them: 98 million lines as Python tuples needs about 20 GB and
        # the runner has 16.
        print(f"sweeping {len(SWEEP)} threshold sets, streaming the hits each time\n",
              flush=True)
        for ident, aln, cov in SWEEP:
            groups, used = build(load_hits(hitsdir), names, ident, aln, cov)
            summarise(groups, names, used, f"id{ident:.0f} aln{aln} cov{cov:.1f}")
            del groups
        return

    outdir, ident, aln, cov = sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    groups, used = build(load_hits(hitsdir), names, ident, aln, cov)
    kept = summarise(groups, names, used, f"id{ident:.0f} aln{aln} cov{cov:.1f}")

    seqs = {}
    name = None
    buf = []
    for line in open(src):
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)

    clustdir = os.path.join(outdir, "clusters")
    os.makedirs(clustdir, exist_ok=True)
    for i, members in enumerate(sorted(kept, key=len, reverse=True)):
        with open(os.path.join(clustdir, f"cl_{i:06d}.fna"), "w") as fh:
            for m in members:
                fh.write(f">{m}\n{seqs[m]}\n")
    print(f"wrote {len(kept)} clusters to {clustdir}", flush=True)


if __name__ == "__main__":
    main()
