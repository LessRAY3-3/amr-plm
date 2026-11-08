#!/usr/bin/env python3
"""Resume public ZIP in verified byte ranges; preserve receipts and check CRC.

Bounded concurrent connections, with verified resumable ranges.
Does not extract or execute archive files.
"""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import time
import urllib.request
import zipfile


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--url", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4, choices=range(1, 33))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    headers = {"User-Agent": "amr-plm-public-research/1.0", "Accept-Encoding": "identity"}
    req = urllib.request.Request(args.url, headers={**headers, "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        if r.status != 206 or not r.headers.get("Content-Range", "").startswith("bytes 0-0/"):
            raise ValueError("server did not honour range")
        size = int(r.headers["Content-Range"].split("/")[-1])
        etag = r.headers.get("ETag")
        modified = r.headers.get("Last-Modified")
        r.read()
    identity = dict(url=args.url, bytes=size, etag=etag, last_modified=modified)
    ip = args.out / "remote_identity.json"
    if ip.exists() and json.loads(ip.read_text()) != identity:
        raise ValueError("remote file changed; refuse to mix ranges")
    ip.write_text(json.dumps(identity, indent=2) + "\n")
    step = 4 * 1024 * 1024
    ranges = [(s, min(s+step, size)-1) for s in range(0, size, step)]

    def fetch(bounds):
        start, end = bounds
        path = args.out / f"range_{start:012d}_{end:012d}.part"
        receipt = path.with_suffix(".json")
        if path.exists() and receipt.exists():
            old = json.loads(receipt.read_text())
            if path.stat().st_size == end-start+1 and digest(path) == old["sha256"]:
                return path
        error = None
        for attempt in range(3):
            try:
                req = urllib.request.Request(args.url, headers={**headers, "Range": f"bytes={start}-{end}"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    if r.status != 206 or r.headers.get("Content-Range") != f"bytes {start}-{end}/{size}":
                        raise ValueError("range mismatch")
                    if r.headers.get("ETag") != etag or r.headers.get("Last-Modified") != modified:
                        raise ValueError("remote identity changed")
                    tmp = path.with_suffix(".tmp")
                    with tmp.open("wb") as f:
                        while True:
                            b = r.read(256 * 1024)
                            if not b:
                                break
                            f.write(b)
                if tmp.stat().st_size != end-start+1:
                    raise ValueError("truncated response")
                tmp.replace(path)
                receipt.write_text(json.dumps(dict(start=start, end=end, sha256=digest(path))) + "\n")
                print("RANGE_OK", start, end, "elapsed", round(time.monotonic()-started), flush=True)
                return path
            except Exception as e:
                error = e
                print("RANGE_RETRY", start, attempt, str(e), flush=True)
                time.sleep(2)
        raise RuntimeError(f"range {start}: {error}")

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        parts = list(pool.map(fetch, ranges))
    final = args.out / "genomes.zip"
    if not final.exists():
        tmp = final.with_suffix(".tmp")
        with tmp.open("wb") as f:
            for p in parts:
                with p.open("rb") as src:
                    for b in iter(lambda: src.read(1024 * 1024), b""):
                        f.write(b)
        tmp.replace(final)
    if final.stat().st_size != size:
        raise ValueError("final size mismatch")
    with zipfile.ZipFile(final) as z:
        bad = z.testzip()
        names = z.namelist()
    if bad is not None:
        raise ValueError("ZIP CRC failure: " + bad)
    receipt = dict(**identity, sha256=digest(final), zip_crc_passed=True,
                   n_members=len(names), elapsed_s=round(time.monotonic()-started, 2))
    (args.out / "complete.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("COMPLETE", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
