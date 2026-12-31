#!/usr/bin/env python3
"""Single-linkage clustering of intergenic regions from BLAST hit files.

Usage:  cluster_from_hits.py INTERGENIC.fna HITSDIR OUTDIR

The thresholds are stated here rather than left to blastn's defaults,
because they decide what counts as one family and so what CMfinder is
later asked to align. A hit between two regions of the same genome is
not evidence of a family and is dropped.
"""
import glob
import os
import sys
from collections import defaultdict

MIN_IDENT = 60.0       # percent identity over the aligned part
MIN_ALN = 40           # aligned length in bp
MIN_GENOMES = 4        # distinct genomes a cluster must draw on


def read_fasta(path):
    seqs, hdr, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if hdr is not None:
                seqs[hdr] = "".join(buf)
            hdr, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if hdr is not None:
        seqs[hdr] = "".join(buf)
    return seqs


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


def genome_of(name):
    return name.rsplit("_", 2)[0]


def main():
    src, hitsdir, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    index = read_fasta(src)
    print(f"{len(index)} regions", flush=True)

    uf = Union()
    n_hits = n_used = 0
    files = sorted(glob.glob(os.path.join(hitsdir, "*.tsv")))
    print(f"{len(files)} hit files", flush=True)
    for path in files:
        for line in open(path):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            n_hits += 1
            q, s = parts[0], parts[1]
            try:
                pid, aln = float(parts[2]), int(parts[3])
            except ValueError:
                continue
            if q == s or pid < MIN_IDENT or aln < MIN_ALN:
                continue
            if genome_of(q) == genome_of(s):
                continue
            uf.join(q, s)
            n_used += 1
    print(f"{n_hits} hit lines, {n_used} joined", flush=True)

    groups = defaultdict(list)
    for name in index:
        if name in uf.parent:
            groups[uf.find(name)].append(name)

    clustdir = os.path.join(outdir, "clusters")
    os.makedirs(clustdir, exist_ok=True)
    kept, sizes = 0, []
    for members in sorted(groups.values(), key=len, reverse=True):
        if len({genome_of(m) for m in members}) < MIN_GENOMES:
            continue
        with open(os.path.join(clustdir, f"cl_{kept:06d}.fna"), "w") as fh:
            for m in members:
                fh.write(f">{m}\n{index[m]}\n")
        kept += 1
        sizes.append(len(members))

    sizes.sort()
    if sizes:
        print(f"clusters kept: {kept}  median {sizes[len(sizes) // 2]}  max {sizes[-1]}  "
              f">=20 seqs: {sum(1 for s in sizes if s >= 20)}", flush=True)
    else:
        print("no clusters passed the genome threshold", flush=True)


if __name__ == "__main__":
    main()
