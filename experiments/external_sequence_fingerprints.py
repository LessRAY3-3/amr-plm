#!/usr/bin/env python3
"""Exact assembly-content fingerprints, insensitive to contig names/order/strand.

Different fragmentation of the same biological genome can still differ. This
does not replace near-duplicate screening, ANI, or patient independence checks.
"""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path

COMPLEMENT = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")


def fingerprint(body):
    sequences, current = [], []
    for line in body.splitlines():
        if line.startswith(b">"):
            if current:
                sequences.append(b"".join(current).upper())
                current = []
        elif line.strip():
            current.append(line.strip())
    if current:
        sequences.append(b"".join(current).upper())
    if not body.startswith(b">") or not sequences:
        raise ValueError("invalid/empty FASTA")
    hashes = []
    for seq in sequences:
        if set(seq) - set(b"ACGTRYKMSWBDHVN"):
            raise ValueError("unknown nucleotide symbol")
        rev = seq.translate(COMPLEMENT)[::-1]
        hashes.append(min(hashlib.sha256(seq).hexdigest(), hashlib.sha256(rev).hexdigest()))
    return dict(canonical_sha256=hashlib.sha256(("\n".join(sorted(hashes))+"\n").encode()).hexdigest(),
                n_contigs=len(sequences), bp=sum(map(len, sequences)))


def one(task):
    path, expected = task
    body = Path(path).read_bytes()
    digest = hashlib.sha256(body).hexdigest()
    if digest != expected:
        raise ValueError("historical file hash drift: " + path)
    return dict(genome_id=Path(path).stem, path=path, file_sha256=digest, **fingerprint(body))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--historical-files", type=Path)
    ap.add_argument("--recovery-summary", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--self-check", action="store_true")
    args = ap.parse_args()
    if args.self_check:
        a = b">a\nAACCGT\n>b\nTTGC\n"
        b = b">renamed\nGCAA\n>another\nACGGTT\n"
        assert fingerprint(a)["canonical_sha256"] == fingerprint(b)["canonical_sha256"]
        assert fingerprint(a)["canonical_sha256"] != fingerprint(a+b">dup\nTTGC\n")["canonical_sha256"]
        try:
            fingerprint(b">bad\nAX?\n")
        except ValueError:
            pass
        else:
            raise AssertionError("accepted invalid DNA")
        print("SELF-CHECK OK")
        return
    with args.historical_files.open() as f:
        historical = list(csv.DictReader(f))
    if any(r["status"] != "OK" for r in historical):
        raise ValueError("historical verification incomplete")
    recovery = json.loads(args.recovery_summary.read_text())
    if recovery["n_restored_identical"] != recovery["n_requested"]:
        raise ValueError("recovery incomplete")
    tasks = [(r["path"], r["sha256"]) for r in historical]
    tasks += [(str(args.recovery_summary.parent/(r["genome_id"]+".fna")), r["actual_sha256"])
              for r in recovery["rows"]]
    if args.out.exists():
        raise ValueError("refuse to overwrite fingerprints")
    with args.out.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=["genome_id", "path", "file_sha256", "canonical_sha256", "n_contigs", "bp"])
        writer.writeheader()
        with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
            for n, row in enumerate(pool.map(one, tasks, chunksize=8), 1):
                writer.writerow(row)
                if n % 1000 == 0:
                    f.flush()
                    print("FINGERPRINTED", n, flush=True)
    print("COMPLETE", len(tasks), flush=True)


if __name__ == "__main__":
    main()
