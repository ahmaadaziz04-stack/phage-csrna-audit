#!/usr/bin/env python3
"""Fetch complete phage genomes from NCBI by UID, in resumable batches.

Usage:  fetch_genomes.py IDFILE OUTDIR [BATCH]

IDFILE holds one NCBI nuccore UID per line. Records are written as
OUTDIR/b_NNNN.gb, BATCH records to a file. A batch file that already
exists and ends in "//" is left alone, so the script can be re-run.
"""
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SLEEP = 0.4          # NCBI asks for no more than 3 requests a second
RETRIES = 4


def fetch(uids):
    params = {
        "db": "nuccore",
        "id": ",".join(uids),
        "rettype": "gbwithparts",
        "retmode": "text",
    }
    tool = os.environ.get("NCBI_TOOL")
    email = os.environ.get("NCBI_EMAIL")
    key = os.environ.get("NCBI_API_KEY")
    if tool:
        params["tool"] = tool
    if email:
        params["email"] = email
    if key:
        params["api_key"] = key
    data = urllib.parse.urlencode(params).encode()
    last = None
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(EUTILS, data=data, timeout=300) as resp:
                return resp.read().decode("utf-8", "replace")
        except (urllib.error.URLError, OSError) as exc:
            last = exc
            time.sleep(2 ** attempt)
    raise SystemExit(f"efetch failed after {RETRIES} tries: {last!r}")


def main():
    idfile, outdir = sys.argv[1], sys.argv[2]
    batch = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    os.makedirs(outdir, exist_ok=True)

    uids = [line.strip() for line in open(idfile) if line.strip()]
    print(f"{len(uids)} UIDs, {batch} per batch", flush=True)

    t0 = time.time()
    written = skipped = 0
    for i in range(0, len(uids), batch):
        path = os.path.join(outdir, f"b_{i // batch:04d}.gb")
        if os.path.exists(path) and os.path.getsize(path) > 1000:
            with open(path, "rb") as fh:
                fh.seek(max(0, os.path.getsize(path) - 8))
                if b"//" in fh.read():
                    skipped += 1
                    continue
        text = fetch(uids[i:i + batch])
        with open(path, "w") as fh:
            fh.write(text)
        written += 1
        if written % 20 == 0:
            frac = (i + batch) / len(uids)
            el = time.time() - t0
            print(f"  {i + batch}/{len(uids)}  [{el:.0f}s, eta {el / max(frac, 1e-9) - el:.0f}s]",
                  flush=True)
        time.sleep(SLEEP)

    print(f"done: {written} batches written, {skipped} already present, "
          f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
