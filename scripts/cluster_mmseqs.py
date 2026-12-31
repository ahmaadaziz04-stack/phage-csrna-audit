#!/usr/bin/env python3
"""Cluster intergenic regions with MMseqs2, then keep the families.

Usage:  cluster_mmseqs.py INTERGENIC.fna OUTDIR [MIN_ID] [COV] [THREADS]

Single linkage was the wrong algorithm here: phage intergenic regions
form a dense similarity network, so A-B and B-C joins chain until a
quarter of the data sits in one component whatever the threshold.
MMseqs2 clusters around representatives instead, so every member
resembles its representative directly and no chain forms.

A cluster is kept when it draws on at least MIN_GENOMES distinct
genomes, which is what makes covariation meaningful at all.
"""
import os
import shutil
import subprocess
import sys
from collections import defaultdict

MIN_GENOMES = 4


def genome_of(name):
    return name.rsplit("_", 2)[0]


def read_fasta(path):
    seqs, hdr, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if hdr is not None:
                seqs[hdr] = "".join(buf)
            hdr, buf = line[1:].split()[0].strip(), []
        else:
            buf.append(line.strip())
    if hdr is not None:
        seqs[hdr] = "".join(buf)
    return seqs


def main():
    src, outdir = sys.argv[1], sys.argv[2]
    min_id = sys.argv[3] if len(sys.argv) > 3 else "0.80"
    cov = sys.argv[4] if len(sys.argv) > 4 else "0.70"
    threads = sys.argv[5] if len(sys.argv) > 5 else str(os.cpu_count() or 2)

    os.makedirs(outdir, exist_ok=True)
    tmp = os.path.join(outdir, "mmtmp")
    prefix = os.path.join(outdir, "mm")

    # easy-cluster detects nucleotide input itself; --search-type is not
    # one of its parameters in MMseqs2 20.
    cmd = ["mmseqs", "easy-cluster", src, prefix, tmp,
           "--min-seq-id", min_id, "-c", cov, "--cov-mode", "1",
           "--threads", threads]
    print(" ".join(cmd), flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout[-4000:] + "\n" + proc.stderr[-4000:] + "\n")
        raise SystemExit(f"mmseqs failed with {proc.returncode}")
    shutil.rmtree(tmp, ignore_errors=True)

    tsv = prefix + "_cluster.tsv"
    groups = defaultdict(list)
    with open(tsv) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 2:
                groups[parts[0]].append(parts[1])
    print(f"{len(groups):,} raw clusters from MMseqs2", flush=True)

    seqs = read_fasta(src)
    clustdir = os.path.join(outdir, "clusters")
    os.makedirs(clustdir, exist_ok=True)

    kept = []
    for members in groups.values():
        if len({genome_of(m) for m in members}) >= MIN_GENOMES:
            kept.append(members)
    kept.sort(key=len, reverse=True)

    for i, members in enumerate(kept):
        with open(os.path.join(clustdir, f"cl_{i:06d}.fna"), "w") as fh:
            for m in members:
                if m in seqs:
                    fh.write(f">{m}\n{seqs[m]}\n")

    sizes = sorted(len(m) for m in kept)
    if sizes:
        print(f"clusters kept: {len(kept):,}  median {sizes[len(sizes) // 2]}  "
              f"max {sizes[-1]:,}  >=20 seqs: {sum(1 for s in sizes if s >= 20):,}  "
              f"largest as % of all regions: {100.0 * sizes[-1] / max(len(seqs), 1):.2f}%",
              flush=True)
    else:
        print("no clusters passed the genome threshold", flush=True)


if __name__ == "__main__":
    main()
