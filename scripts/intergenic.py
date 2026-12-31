#!/usr/bin/env python3
"""Extract intergenic regions from GenBank records.

Usage:  intergenic.py GBDIR OUT.fna [MIN_LEN] [MAX_GENOME]

A region is the stretch between two annotated features, taken on the
forward strand, at least MIN_LEN bp long. Records longer than
MAX_GENOME are dropped: at this size they are bacterial chromosomes
that matched the phage query through a resident prophage.

Headers are >ACCESSION_start_end with 0-based, half-open coordinates,
which is the form the clustering step and CMfinder expect.
"""
import glob
import os
import sys

from Bio import SeqIO

FEATURES = {"CDS", "tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA"}


def spans(record):
    out = []
    for feat in record.features:
        if feat.type not in FEATURES:
            continue
        try:
            out.append((int(feat.location.start), int(feat.location.end)))
        except (TypeError, ValueError):
            continue          # a join across the origin, or a fuzzy end
    return sorted(out)


def merge(intervals):
    merged = []
    for start, end in intervals:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def main():
    gbdir, outpath = sys.argv[1], sys.argv[2]
    min_len = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    max_genome = int(sys.argv[4]) if len(sys.argv) > 4 else 1_000_000

    files = sorted(glob.glob(os.path.join(gbdir, "*.gb")))
    print(f"{len(files)} GenBank files", flush=True)

    n_rec = n_kept = n_big = n_reg = 0
    total_bp = 0
    with open(outpath, "w") as out:
        for fi, path in enumerate(files, 1):
            for record in SeqIO.parse(path, "genbank"):
                n_rec += 1
                seq = str(record.seq).upper()
                if len(seq) > max_genome:
                    n_big += 1
                    continue
                if not seq or seq.count("N") > 0.1 * len(seq):
                    continue
                n_kept += 1
                acc = record.id.split(".")[0]
                occupied = merge(spans(record))
                pos = 0
                gaps = []
                for start, end in occupied:
                    if start - pos >= min_len:
                        gaps.append((pos, start))
                    pos = max(pos, end)
                if len(seq) - pos >= min_len:
                    gaps.append((pos, len(seq)))
                for start, end in gaps:
                    piece = seq[start:end]
                    if piece.count("N") > 0.05 * len(piece):
                        continue
                    out.write(f">{acc}_{start}_{end}\n{piece}\n")
                    n_reg += 1
                    total_bp += len(piece)
            if fi % 25 == 0:
                print(f"  {fi}/{len(files)} files, {n_reg} regions", flush=True)

    print(f"records seen {n_rec}, kept {n_kept}, dropped as too long {n_big}", flush=True)
    print(f"regions >= {min_len} bp: {n_reg}, {total_bp / 1e6:.1f} Mb", flush=True)


if __name__ == "__main__":
    main()
