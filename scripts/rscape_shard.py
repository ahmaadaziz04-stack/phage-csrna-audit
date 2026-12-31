#!/usr/bin/env python3
"""Run R-scape on CMfinder motifs and record covariation WITH its power.

Usage:  rscape_shard.py MOTIFDIR OUT.csv [NWORKERS]

For every alignment this records not only how many base pairs covary but
how many could have been seen to covary at all. A covarying pair in an
alignment with no power is not evidence; a zero count in an alignment
with no power is not absence of evidence. Both numbers are needed, and
only the first is usually reported.

Columns: cluster, motif, nseq, alen, avgid, nbpairs, n_cov,
n_pairs_scored, n_power10, n_power20, sum_power, max_power.
"""
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

# R-scape writes these blocks to stdout; the line anchors need re.M.
MSA = re.compile(
    r"^# MSA \S+\s+nseq (\d+) \((\d+)\) alen (\d+) \((\d+)\) avgid ([\d.]+)", re.M)
GTP = re.compile(
    r"^# GTp\s+\S+\s+\[[^\]]*\]\s+\[(\d+) \| (\d+) (\d+) (\d+) \|", re.M)
PWR = re.compile(r"^\s*(\*?)\s*(\d+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s*$")

TIMEOUT_S = 600


def run_one(path):
    cluster = os.path.basename(os.path.dirname(path))
    motif = os.path.basename(path)
    tmp = tempfile.mkdtemp(prefix="rs_")
    row = {
        "cluster": cluster, "motif": motif,
        "nseq": "", "alen": "", "avgid": "", "nbpairs": "", "n_cov": "",
        "n_pairs_scored": 0, "n_power10": 0, "n_power20": 0,
        "sum_power": 0.0, "max_power": 0.0,
    }
    try:
        proc = subprocess.run(["R-scape", "--outdir", tmp, "-s", path],
                              capture_output=True, text=True, timeout=TIMEOUT_S)
        out = proc.stdout
        m = MSA.search(out)
        if m:
            row["nseq"], row["alen"], row["avgid"] = m.group(1), m.group(3), m.group(5)
        g = GTP.search(out)
        if g:
            row["nbpairs"], row["n_cov"] = g.group(1), g.group(2)

        # the power table: one line per scored pair, last column is power
        n = n10 = n20 = 0
        total = 0.0
        best = 0.0
        for line in out.splitlines():
            p = PWR.match(line)
            if not p:
                continue
            power = float(p.group(5))
            n += 1
            total += power
            best = max(best, power)
            if power >= 0.10:
                n10 += 1
            if power >= 0.20:
                n20 += 1
        row["n_pairs_scored"] = n
        row["n_power10"] = n10
        row["n_power20"] = n20
        row["sum_power"] = round(total, 4)
        row["max_power"] = round(best, 4)
    except Exception:                                  # noqa: BLE001
        pass
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return row


def main():
    motifdir, outpath = sys.argv[1], sys.argv[2]
    nworkers = int(sys.argv[3]) if len(sys.argv) > 3 else os.cpu_count() or 2

    motifs = sorted(glob.glob(os.path.join(motifdir, "*", "*.motif.*")))
    motifs = [m for m in motifs if not m.endswith((".temp", ".dnd", ".gap"))]
    print(f"{len(motifs)} motif alignments, {nworkers} workers", flush=True)

    fields = ["cluster", "motif", "nseq", "alen", "avgid", "nbpairs", "n_cov",
              "n_pairs_scored", "n_power10", "n_power20", "sum_power", "max_power"]
    done = 0
    with open(outpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        with ProcessPoolExecutor(max_workers=nworkers) as ex:
            for row in ex.map(run_one, motifs, chunksize=4):
                w.writerow(row)
                done += 1
                if done % 200 == 0:
                    fh.flush()
                    print(f"  {done}/{len(motifs)}", flush=True)
    print(f"finished: {done} alignments -> {outpath}", flush=True)


if __name__ == "__main__":
    main()
