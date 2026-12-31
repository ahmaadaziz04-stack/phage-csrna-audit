#!/usr/bin/env python3
"""Cluster intergenic regions by all-against-all BLASTN, single linkage.

Usage:  cluster.py INTERGENIC.fna OUTDIR [THREADS]

Steps: makeblastdb, then blastn of the whole file against itself in
chunks, then single-linkage union-find over the hits that pass the
thresholds below, then one FASTA per cluster that draws on at least
MIN_GENOMES distinct genomes.

The thresholds are stated here rather than left to blastn's defaults,
because they decide what counts as the same family and therefore what
CMfinder is later asked to align.
"""
import glob
import os
import subprocess
import sys
from collections import defaultdict

EVALUE = "1e-5"
MIN_IDENT = 60.0       # percent identity over the aligned part
MIN_ALN = 40           # aligned length in bp
MIN_GENOMES = 4        # distinct genomes a cluster must draw on
CHUNK = 5000           # query sequences per blastn call
MAX_TARGETS = "500"


def read_fasta(path):
    seqs, hdr, buf = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if hdr is not None:
                seqs.append((hdr, "".join(buf)))
            hdr, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if hdr is not None:
        seqs.append((hdr, "".join(buf)))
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


def main():
    src, outdir = sys.argv[1], sys.argv[2]
    threads = sys.argv[3] if len(sys.argv) > 3 else str(os.cpu_count() or 2)
    os.makedirs(outdir, exist_ok=True)
    blast_dir = os.path.join(outdir, "blast")
    os.makedirs(blast_dir, exist_ok=True)

    seqs = read_fasta(src)
    print(f"{len(seqs)} regions", flush=True)

    db = os.path.join(blast_dir, "db")
    if not os.path.exists(db + ".nhr") and not os.path.exists(db + ".nin"):
        subprocess.run(["makeblastdb", "-in", src, "-dbtype", "nucl", "-out", db],
                       check=True, capture_output=True)
        print("database built", flush=True)

    # all-against-all, in query chunks so a crash does not lose everything
    for ci in range(0, len(seqs), CHUNK):
        hits = os.path.join(blast_dir, f"hits_{ci // CHUNK:04d}.tsv")
        if os.path.exists(hits):
            continue
        qpath = os.path.join(blast_dir, "q.fna")
        with open(qpath, "w") as fh:
            for hdr, s in seqs[ci:ci + CHUNK]:
                fh.write(f">{hdr}\n{s}\n")
        subprocess.run(
            ["blastn", "-task", "blastn", "-query", qpath, "-db", db,
             "-outfmt", "6 qseqid sseqid pident length evalue",
             "-evalue", EVALUE, "-max_target_seqs", MAX_TARGETS,
             "-num_threads", threads, "-out", hits],
            check=True)
        print(f"  blast chunk {ci // CHUNK + 1}/{(len(seqs) + CHUNK - 1) // CHUNK}", flush=True)

    # single linkage over the hits that pass the thresholds
    uf = Union()
    n_hits = n_used = 0
    for path in sorted(glob.glob(os.path.join(blast_dir, "hits_*.tsv"))):
        for line in open(path):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            n_hits += 1
            q, s, pid, aln = parts[0], parts[1], float(parts[2]), int(parts[3])
            if q == s or pid < MIN_IDENT or aln < MIN_ALN:
                continue
            if q.rsplit("_", 2)[0] == s.rsplit("_", 2)[0]:
                continue          # same genome: not evidence of a family
            uf.join(q, s)
            n_used += 1
    print(f"{n_hits} hit lines, {n_used} joined", flush=True)

    groups = defaultdict(list)
    index = dict(seqs)
    for name in index:
        if name in uf.parent:
            groups[uf.find(name)].append(name)

    kept = 0
    sizes = []
    for members in sorted(groups.values(), key=len, reverse=True):
        genomes = {m.rsplit("_", 2)[0] for m in members}
        if len(genomes) < MIN_GENOMES:
            continue
        path = os.path.join(outdir, "clusters", f"cl_{kept:06d}.fna")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            for m in members:
                fh.write(f">{m}\n{index[m]}\n")
        kept += 1
        sizes.append(len(members))

    sizes.sort()
    if sizes:
        med = sizes[len(sizes) // 2]
        deep = sum(1 for s in sizes if s >= 20)
        print(f"clusters kept: {kept}  median {med}  max {sizes[-1]}  "
              f">=20 seqs: {deep}", flush=True)
    else:
        print("no clusters passed the genome threshold", flush=True)


if __name__ == "__main__":
    main()
