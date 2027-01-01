#!/usr/bin/env python3
"""Run CMfinder over one shard of the intergenic-region clusters.

Usage:  run_shard.py SHARD NSHARDS [NWORKERS] [LIMIT]

LIMIT, if given, caps how many clusters of the shard are run. It exists
for the smoke test; leave it off for a real run.

Clusters are sorted largest-first and then dealt out round-robin to the
shards, so every shard gets a comparable mix of cheap and expensive work
(CMfinder cost grows roughly as the cube of the number of sequences).

Each cluster is subsampled to CAP sequences before CMfinder sees it, for
the same reason. Output goes to out/<cluster>/ plus out/log_<shard>.csv.
"""
import csv
import glob
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

CAP = 50                      # CMfinder gains little past ~50 sequences
TIMEOUT_S = 3600              # per cluster
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# CLUSTERS_DIR and OUT_DIR let the same script serve Pass A (clusters in
# the repo) and Pass B (clusters built by an earlier job in the run).
CLUST = os.environ.get("CLUSTERS_DIR") or os.path.join(ROOT, "clusters")
OUT = os.environ.get("OUT_DIR") or os.path.join(ROOT, "out")


def find_cmfinder():
    """Return the CMfinder driver script, whatever bioconda called it."""
    for name in ("cmfinder04.pl", "cmfinder.pl", "cmfinder04", "cmfinder"):
        path = shutil.which(name)
        if path:
            return name, path
    raise SystemExit("CMfinder not found on PATH")


CMF_NAME = None


def read_fasta(path):
    seqs, hdr, buf = [], None, []
    for line in open(path):
        if line.startswith(">"):
            if hdr is not None:
                seqs.append((hdr, "".join(buf)))
            hdr, buf = line.strip(), []
        else:
            buf.append(line.strip())
    if hdr is not None:
        seqs.append((hdr, "".join(buf)))
    return seqs


def run_cluster(name):
    """Run CMfinder on one cluster. Returns (name, rc, seconds, n_motifs)."""
    global CMF_NAME
    if CMF_NAME is None:
        CMF_NAME = find_cmfinder()[0]
    tag = name[:-4] if name.endswith(".fna") else name
    dest = os.path.join(OUT, tag)
    if os.path.isdir(dest):
        return (name, 0, 0.0, len(glob.glob(os.path.join(dest, "*.motif.*"))))
    tmp = tempfile.mkdtemp(prefix="cmf_")
    t0 = time.time()
    try:
        seqs = read_fasta(os.path.join(CLUST, name))
        if len(seqs) > CAP:
            # Seed from a stable digest of the cluster name, not from
            # hash(): Python salts string hashing per process, so hash()
            # would give a different subsample on every run.
            seed = int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "big")
            seqs = random.Random(seed).sample(seqs, CAP)
        with open(os.path.join(tmp, "in.fna"), "w") as fh:
            for h, s in seqs:
                fh.write(h + "\n" + s + "\n")
        proc = subprocess.run(
            [CMF_NAME, "-c", "20", "-f", "0.6", "-combine", "in.fna"],
            cwd=tmp, capture_output=True, text=True, timeout=TIMEOUT_S)
        motifs = [f for f in os.listdir(tmp) if ".motif." in f]
        os.makedirs(dest, exist_ok=True)
        for m in motifs:
            shutil.copy(os.path.join(tmp, m), os.path.join(dest, m))
        open(os.path.join(dest, ".done"), "w").write(str(proc.returncode))
        return (name, proc.returncode, time.time() - t0, len(motifs))
    except Exception as exc:                      # noqa: BLE001
        os.makedirs(dest, exist_ok=True)
        open(os.path.join(dest, ".done"), "w").write("ERR " + repr(exc)[:120])
        return (name, -2, time.time() - t0, 0)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    shard = int(sys.argv[1])
    nshards = int(sys.argv[2])
    nworkers = int(sys.argv[3]) if len(sys.argv) > 3 else os.cpu_count() or 2
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else 0

    name, path = find_cmfinder()
    print(f"CMfinder driver: {name} -> {path}", flush=True)

    sizes = {}
    for f in glob.glob(os.path.join(CLUST, "cl_*.fna")):
        with open(f) as fh:
            sizes[os.path.basename(f)] = sum(1 for line in fh if line[0] == ">")
    # MIN_SEQS skips the clusters that cannot carry a result: Pass A
    # measured that below about 20 sequences almost no alignment has a
    # base pair with detectable covariation power, so running CMfinder
    # on them only makes candidates that would be discarded later.
    min_seqs = int(os.environ.get("MIN_SEQS", "0"))
    if min_seqs:
        sizes = {c: n for c, n in sizes.items() if n >= min_seqs}
        print(f"keeping {len(sizes)} clusters with >= {min_seqs} sequences", flush=True)

    ordered = sorted(sizes, key=lambda c: (-sizes[c], c))
    todo = ordered[shard::nshards]
    if limit:
        todo = todo[:limit]

    deep = sum(1 for c in todo if sizes[c] >= 20)
    print(f"shard {shard}/{nshards}: {len(todo)} clusters, {deep} with >=20 seqs, "
          f"{nworkers} workers", flush=True)

    os.makedirs(OUT, exist_ok=True)
    log = open(os.path.join(OUT, f"log_{shard}.csv"), "w", newline="")
    w = csv.writer(log)
    w.writerow(["cluster", "n_seqs", "rc", "seconds", "n_motifs"])
    done = 0
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=nworkers) as ex:
        for cname, rc, secs, nm in ex.map(run_cluster, todo, chunksize=1):
            w.writerow([cname, sizes[cname], rc, round(secs, 1), nm])
            done += 1
            if done % 25 == 0:
                log.flush()
                print(f"  {done}/{len(todo)}  [{time.time() - t0:.0f}s]", flush=True)
    log.flush()
    log.close()
    total_motifs = len(glob.glob(os.path.join(OUT, "*", "*.motif.*")))
    print(f"shard {shard} finished: {done} clusters, {total_motifs} motif files, "
          f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
