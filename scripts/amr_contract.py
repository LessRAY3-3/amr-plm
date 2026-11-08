"""Shared, conservative data contracts; no clinical breakpoints are assumed."""

import json
import hashlib
import re
from datetime import date
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify_source(row: dict) -> str:
    """Prediction markers override a laboratory evidence flag, never vice versa."""
    fields = [str(row.get(k, "") or "").strip().lower() for k in
              ("evidence", "method", "laboratory_typing_method")]
    comp = str(row.get("computational_method", "") or "").strip()
    if comp or any(re.search(r"computational|predict", s) for s in fields):
        return "predicted"
    if fields[0] == "laboratory method":
        return "confirmed_laboratory"
    return "unverified"


def normalize_drug(name: str) -> str:
    value = re.sub(r"\s+", " ", str(name).strip().lower())
    value = re.sub(r"[_-]", "/", value)
    return {"tazobactam/piperacillin": "piperacillin/tazobactam",
            "avibactam/ceftazidime": "ceftazidime/avibactam",
            "cefpodoxime proxetil": "cefpodoxime"}.get(value, value)


def collection_year(row: dict) -> str:
    """Use single valid ISO dates; any ambiguous nonmissing field vetoes the year."""
    years = set()
    missing = {"", "missing", "not collected", "not provided", "not applicable",
               "unknown", "na", "n/a", "nan", "null"}
    for key in ("collection_year", "collection_date"):
        raw = str(row.get(key, "") or "").strip()
        if raw.lower() in missing:
            continue
        match = re.fullmatch(r"((?:19|20)\d{2})(?:-\d{2}(?:-\d{2})?)?", raw)
        if not match:
            return ""
        try:
            date.fromisoformat(raw + {4: "-01-01", 7: "-01", 10: ""}[len(raw)])
        except ValueError:
            return ""
        years.add(match[1])
    return next(iter(years)) if len(years) == 1 else ""


def read_fasta(path: Path) -> dict[str, str]:
    seqs = {}
    name, chunks = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(chunks).upper()
            name, chunks = line[1:].split()[0], []
            if name in seqs:
                raise ValueError(f"duplicate FASTA id: {name}")
        elif line.strip():
            if name is None:
                raise ValueError("sequence before FASTA header")
            chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    if any(not s for s in seqs.values()):
        raise ValueError("empty FASTA sequence")
    return seqs


def arrays_sha256(arrays):
    payload = {key: {"dtype": str(value.dtype), "value": value.tolist()}
               for key, value in sorted(arrays.items())}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
