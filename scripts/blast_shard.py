#!/usr/bin/env python3
"""BLAST one shard of the intergenic regions against all of them.

Usage:  blast_shard.py INTERGENIC.fna SHARD NSHARDS OUT.tsv [THREADS]

The whole file is the database; this shard supplies only part of the
queries. Splitting the queries rather than the database keeps every hit
that the single-job version would have found, so the clustering that
follows is unchanged.
"""
import os
import subprocess
import sys

EVALUE = "1e-5"
MAX_TARGETS = "500"


def main():
    src, shard, nshards, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    threads = sys.argv[5] if len(sys.argv) > 5 else str(os.cpu_count() or 2)

    db = "db"
    if not (os.path.exists(db + ".nhr") or os.path.exists(db + ".nin")):
        subprocess.run(["makeblastdb", "-in", src, "-dbtype", "nucl", "-out", db],
                       check=True, capture_output=True)
        print("database built", flush=True)

    # write this shard's queries, dealt out round-robin so each shard
    # gets a comparable mix of long and short regions
    qpath = f"q_{shard}.fna"
    kept = 0
    with open(src) as fh, open(qpath, "w") as q:
        i = -1
        write = False
        for line in fh:
            if line.startswith(">"):
                i += 1
                write = (i % nshards == shard)
                if write:
                    kept += 1
            if write:
                q.write(line)
    print(f"shard {shard}/{nshards}: {kept} query regions, {threads} threads", flush=True)

    subprocess.run(
        ["blastn", "-task", "blastn", "-query", qpath, "-db", db,
         "-outfmt", "6 qseqid sseqid pident length evalue",
         "-evalue", EVALUE, "-max_target_seqs", MAX_TARGETS,
         "-num_threads", threads, "-out", out],
        check=True)

    with open(out) as fh:
        n = sum(1 for _ in fh)
    print(f"shard {shard} finished: {n} hit lines -> {out}", flush=True)


if __name__ == "__main__":
    main()
