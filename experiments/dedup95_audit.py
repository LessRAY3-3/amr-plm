#!/usr/bin/env python3
"""Audit frozen splits for near-duplicate (MMseqs2 95%) leakage.

Given a native MMseqs2 representative/member TSV (95% identity clustering of
the allele FASTA whose headers are allele_ids such as TEM-1/KPC-2), this
audit checks every frozen split under data/processed/splits for clusters
whose genomes span both train and test.

Mapping contract: the TSV members are allele_ids, NOT gene_inventory
sequence_ids (the two id spaces have zero intersection). allele_id ->
genome_id comes from the canonical protein-allele rows of
data/processed/amrfinder_variants.csv via the same rules as
scripts/17b_embed_alleles.py protein_allele_rows (gene_symbol starts with
"bla", element_subtype == "AMR"; promoter p_ symbols and POINT rows
excluded). On top of that mapping the audit takes connected components over
rep/member edges: cluster_id is the component (canonical = lexicographically
smallest allele_id in the component), NOT the raw representative id, so
cascaded/partial TSVs cannot split one biological cluster into several ids.
Label genomes carrying no TSV-mapped allele form unmapped singletons and are
counted explicitly (same policy as genome_clonal's unmapped_singletons).
Zero mapping coverage (no TSV allele found among the variants protein
alleles) is a fail-closed condition, not a "clean" verdict.

Per split it reports: n_train/test (rows and genomes), shared-cluster count,
train/test genomes touched by shared clusters (count + fraction), largest
shared cluster (genomes), unmapped-singleton counts, and the same genome
counts per (species, drug) cell.

Outputs (default tmp/dedup95_audit, never results/ unless --out-dir says so):
* summary.json    -- readable summary incl. full provenance
* per_cluster.csv -- one row per component touching train/test (+ singletons)
* per_cell.csv    -- one row per split x (species, drug)
Outputs are deterministic given the inputs (no timestamps) and written
atomically. An existing file with different content is never overwritten
(fail-closed); re-running with identical inputs is a no-op.

Operational guidance (NOT a scientific determination):
* any shared cluster in any split -> a dedup-95 sensitivity rerun is worth
  considering ("值得跑敏感性");
* zero shared clusters -> "未发现95%簇跨侧" under this variants+TSV mapping
  only -- do NOT report this as genome-wide absence of near-duplicate
  leakage.

Fail-closed on: missing/empty inputs, empty TSV, member in multiple clusters
with different representatives, zero allele mapping coverage, invalid split
indices, labels_sha256 stored in an npz that does not match the labels file,
sidecar contract mismatch.

Usage (repo root):
  python experiments/dedup95_audit.py --cluster-tsv path/to/mmseqs95_cluster.tsv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_VARIANTS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_SPLITS_DIR = REPO / "data/processed/splits"
DEFAULT_OUT_DIR = REPO / "tmp" / "dedup95_audit"
ALL_SPLITS = ("random", "genome_clonal", "family", "time")

PER_CLUSTER_COLUMNS = [
    "split", "cluster_id", "kind", "n_tsv_members", "n_genomes",
    "n_train_genomes", "n_test_genomes", "shared", "train_genomes", "test_genomes",
]
PER_CELL_COLUMNS = [
    "split", "species", "drug",
    "n_train_genomes", "n_train_genomes_in_shared",
    "frac_train_genomes_in_shared",
    "n_test_genomes", "n_test_genomes_in_shared",
    "frac_test_genomes_in_shared",
]


class AuditError(Exception):
    """Input validation / output safety failure (fail-closed)."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def arrays_sha256(arrays: dict) -> str:
    """Same canonical fingerprint as scripts/amr_contract.py (frozen contracts)."""
    payload = {key: {"dtype": str(value.dtype), "value": value.tolist()}
               for key, value in sorted(arrays.items())}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _require_file(path: Path, role: str) -> Path:
    if not path.is_file():
        raise AuditError(f"missing required input ({role}): {path}")
    return path


def _display(path: Path) -> str:
    resolved = Path(path).resolve()
    try:
        return resolved.relative_to(REPO).as_posix()
    except ValueError:
        return str(resolved)


def load_labels(path: Path) -> list[dict]:
    """audit_v3 genome x drug labels; fail-closed on schema/duplicates."""
    _require_file(path, "labels")
    with Path(path).open(newline="") as fh:
        reader = csv.DictReader(fh)
        required = {"genome_id", "species", "drug"}
        if reader.fieldnames is None or required - set(reader.fieldnames):
            raise AuditError(f"labels missing columns {sorted(required - set(reader.fieldnames or []))}")
        rows = [dict(row) for row in reader]
    if not rows:
        raise AuditError("empty labels")
    seen = set()
    for row in rows:
        if not row["genome_id"] or not row["drug"]:
            raise AuditError("labels contain empty genome_id or drug")
        key = (row["genome_id"], row["drug"])
        if key in seen:
            raise AuditError(f"duplicate genome x drug label: {key}")
        seen.add(key)
    return rows


def load_protein_allele_rows(path: Path) -> tuple[int, int, dict[str, set[str]]]:
    """Canonical bla protein-allele rows via scripts/17b_embed_alleles.py.

    Returns (n_raw_variant_rows, n_protein_allele_rows, allele_id -> genomes).
    The allele_id rules (bla prefix, AMR subtype, promoter/POINT exclusion)
    stay single-sourced in 17b_embed_alleles.protein_allele_rows.
    """
    _require_file(path, "variants")
    if str(REPO / "scripts") not in sys.path:
        sys.path.insert(0, str(REPO / "scripts"))
    spec = importlib.util.spec_from_file_location("embed_17b_alleles", REPO / "scripts/17b_embed_alleles.py")
    if spec is None or spec.loader is None:
        raise AuditError("cannot load scripts/17b_embed_alleles.py")
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
        variants = pd.read_csv(path, dtype=str, keep_default_na=False)
        rows = module.protein_allele_rows(variants)
    except ValueError as exc:
        raise AuditError(f"variants: {exc}") from exc
    except ImportError as exc:
        raise AuditError(f"17b_embed_alleles unavailable: {exc}") from exc
    if len(rows) == 0:
        raise AuditError("no bla protein-allele rows in variants")
    allele_genomes: dict[str, set[str]] = {}
    for genome, allele in zip(rows["genome_id"], rows["allele_id"]):
        if not str(genome) or not str(allele):
            raise AuditError("variants protein-allele rows contain empty genome_id or allele_id")
        allele_genomes.setdefault(str(allele), set()).add(str(genome))
    return len(variants), len(rows), allele_genomes


def load_cluster_tsv(path: Path) -> dict[str, str]:
    """Native MMseqs TSV: representative TAB member -> member: representative."""
    _require_file(path, "cluster TSV")
    clusters: dict[str, str] = {}
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 2 or not fields[0] or not fields[1]:
            raise AuditError("expected native MMseqs representative/member TSV with 2 non-empty fields")
        rep, member = fields
        if member in clusters and clusters[member] != rep:
            raise AuditError(f"member in multiple clusters: {member}")
        clusters[member] = rep
    if not clusters:
        raise AuditError("empty cluster TSV (no representative/member pairs)")
    return clusters


def connected_components(clusters: dict[str, str]) -> dict[str, str]:
    """allele_id -> component id (canonical = min allele id in component).

    Connected components over rep/member edges, not raw representative ids:
    a representative that is itself a member of another cluster merges the
    two clusters (scripts/15_make_splits.py connected_genome_groups semantics,
    kept at allele level so per-cluster reporting stays possible).
    """
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    for member, rep in clusters.items():
        union(rep, member)
    return {seq: find(seq) for seq in parent}


def _frac(numer: int, denom: int) -> float:
    return round(numer / denom, 6) if denom else 0.0


def load_split(splits_dir: Path, name: str, labels_sha: str, n_rows: int) -> dict:
    """Load + validate one frozen split; returns arrays and its arrays_sha256."""
    npz_path = splits_dir / f"{name}.npz"
    _require_file(npz_path, f"split npz ({name})")
    with np.load(npz_path, allow_pickle=False) as loaded:
        arrays = {key: np.asarray(loaded[key]) for key in loaded.files}
    required = {"train_idx", "test_idx", "excluded_idx", "labels_sha256"}
    if required - set(arrays):
        raise AuditError(f"{name}: missing split arrays {sorted(required - set(arrays))}")
    parts: dict[str, set[int]] = {}
    for key in ("train_idx", "test_idx", "excluded_idx"):
        arr = arrays[key]
        if arr.ndim != 1 or arr.dtype.kind not in "iu":
            raise AuditError(f"{name}: invalid indices: {key}")
        values = arr.tolist()
        if len(set(values)) != len(values):
            raise AuditError(f"{name}: duplicate split index in {key}")
        if values and (min(values) < 0 or max(values) >= n_rows):
            raise AuditError(f"{name}: index out of range in {key}")
        parts[key] = set(values)
    if parts["train_idx"] & parts["test_idx"] or parts["train_idx"] & parts["excluded_idx"] \
            or parts["test_idx"] & parts["excluded_idx"]:
        raise AuditError(f"{name}: split indices overlap")
    if not parts["train_idx"] or not parts["test_idx"]:
        raise AuditError(f"{name}: empty split side")
    if set().union(*parts.values()) != set(range(n_rows)):
        raise AuditError(f"{name}: split indices do not cover all label rows")
    stored_sha = str(arrays["labels_sha256"])
    if stored_sha != labels_sha:
        raise AuditError(f"{name}: labels_sha256 in npz ({stored_sha}) does not match labels file ({labels_sha})")
    computed = arrays_sha256(arrays)
    sidecar = splits_dir / f"{name}.json"
    if sidecar.is_file():
        contract = json.loads(sidecar.read_text())
        if contract.get("arrays_sha256") not in (None, computed):
            raise AuditError(f"{name}: sidecar arrays_sha256 does not match npz contents")
        if contract.get("labels_sha256") not in (None, labels_sha):
            raise AuditError(f"{name}: sidecar labels_sha256 does not match labels file")
    return {"arrays": arrays, "arrays_sha256": computed, "npz_path": npz_path}


def audit_split(name: str, split: dict, rows: list[dict],
                allele_genomes: dict[str, set[str]], comp_of: dict[str, str]) -> dict:
    """Per-split leakage metrics + per-cluster / per-cell CSV rows."""
    arrays = split["arrays"]
    index_of_side = {side: arrays[f"{side}_idx"].tolist() for side in ("train", "test")}
    genomes_of_side = {
        side: {rows[i]["genome_id"] for i in indices} for side, indices in index_of_side.items()
    }
    excluded_genomes = {rows[i]["genome_id"] for i in arrays["excluded_idx"].tolist()}
    if genomes_of_side["train"] & genomes_of_side["test"]:
        raise AuditError(f"{name}: genome leakage between train and test")
    if (genomes_of_side["train"] | genomes_of_side["test"]) & excluded_genomes:
        raise AuditError(f"{name}: genome leakage between excluded and train/test")

    # component id -> genomes carrying a TSV-mapped allele in that component
    comp_genomes: dict[str, set[str]] = {}
    mapped_genomes: set[str] = set()
    for allele, gset in allele_genomes.items():
        if allele in comp_of:
            comp_genomes.setdefault(comp_of[allele], set()).update(gset)
            mapped_genomes.update(gset)

    train_genomes, test_genomes = genomes_of_side["train"], genomes_of_side["test"]
    shared_ids = {
        cid for cid, gset in comp_genomes.items()
        if gset & train_genomes and gset & test_genomes
    }
    shared_genome_set = set().union(*(comp_genomes[cid] for cid in shared_ids)) if shared_ids else set()
    train_shared = train_genomes & shared_genome_set
    test_shared = test_genomes & shared_genome_set
    max_shared = max((len(comp_genomes[cid] & (train_genomes | test_genomes)) for cid in shared_ids),
                     default=0)

    n_tsv_members_of: dict[str, int] = {}
    for cid in comp_of.values():
        n_tsv_members_of[cid] = n_tsv_members_of.get(cid, 0) + 1
    cluster_rows = []
    touching = sorted(
        (cid for cid, gset in comp_genomes.items() if gset & (train_genomes | test_genomes)),
        key=lambda cid: (cid not in shared_ids, -len(comp_genomes[cid]), cid))
    for cid in touching:
        gset = comp_genomes[cid]
        tr, te = sorted(gset & train_genomes), sorted(gset & test_genomes)
        cluster_rows.append({
            "split": name, "cluster_id": cid, "kind": "connected_component",
            "n_tsv_members": n_tsv_members_of.get(cid, 0), "n_genomes": len(gset),
            "n_train_genomes": len(tr), "n_test_genomes": len(te),
            "shared": str(cid in shared_ids),
            "train_genomes": ";".join(tr), "test_genomes": ";".join(te),
        })
    singleton_train = sorted(train_genomes - mapped_genomes)
    singleton_test = sorted(test_genomes - mapped_genomes)
    for genome in singleton_train:
        cluster_rows.append({
            "split": name, "cluster_id": f"singleton:{genome}", "kind": "unmapped_singleton",
            "n_tsv_members": 0, "n_genomes": 1, "n_train_genomes": 1, "n_test_genomes": 0,
            "shared": "False", "train_genomes": genome, "test_genomes": "",
        })
    for genome in singleton_test:
        cluster_rows.append({
            "split": name, "cluster_id": f"singleton:{genome}", "kind": "unmapped_singleton",
            "n_tsv_members": 0, "n_genomes": 1, "n_train_genomes": 0, "n_test_genomes": 1,
            "shared": "False", "train_genomes": "", "test_genomes": genome,
        })

    cell_rows = []
    cells = sorted({(rows[i]["species"], rows[i]["drug"]) for i in index_of_side["train"]}
                   | {(rows[i]["species"], rows[i]["drug"]) for i in index_of_side["test"]})
    for species, drug in cells:
        counts = {}
        for side, indices in index_of_side.items():
            gset = {rows[i]["genome_id"] for i in indices
                    if rows[i]["species"] == species and rows[i]["drug"] == drug}
            counts[side] = (len(gset), len(gset & shared_genome_set))
        n_tr, n_tr_shared = counts["train"]
        n_te, n_te_shared = counts["test"]
        cell_rows.append({
            "split": name, "species": species, "drug": drug,
            "n_train_genomes": n_tr, "n_train_genomes_in_shared": n_tr_shared,
            "frac_train_genomes_in_shared": _frac(n_tr_shared, n_tr),
            "n_test_genomes": n_te, "n_test_genomes_in_shared": n_te_shared,
            "frac_test_genomes_in_shared": _frac(n_te_shared, n_te),
        })

    metrics = {
        "n_train_rows": len(index_of_side["train"]),
        "n_test_rows": len(index_of_side["test"]),
        "n_train_genomes": len(train_genomes),
        "n_test_genomes": len(test_genomes),
        "n_shared_clusters": len(shared_ids),
        "leakage_found": bool(shared_ids),
        "n_train_genomes_in_shared_clusters": len(train_shared),
        "frac_train_genomes_in_shared_clusters": _frac(len(train_shared), len(train_genomes)),
        "n_test_genomes_in_shared_clusters": len(test_shared),
        "frac_test_genomes_in_shared_clusters": _frac(len(test_shared), len(test_genomes)),
        "max_shared_cluster_genomes": max_shared,
        "n_unmapped_singleton_train_genomes": len(singleton_train),
        "n_unmapped_singleton_test_genomes": len(singleton_test),
        "n_components_touching_train_or_test": len(touching),
    }
    return {"metrics": metrics, "cluster_rows": cluster_rows, "cell_rows": cell_rows}


def _csv_text(columns: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def publish(out_dir: Path, files: dict[str, str]) -> None:
    """Atomic multi-file publish; never overwrite differing content."""
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, content in files.items():
        target = out_dir / name
        if target.exists() and target.read_text() != content:
            raise AuditError(f"refusing to overwrite different existing file: {target}")
    staged = []
    try:
        for name, content in files.items():
            target = out_dir / name
            if target.exists():
                continue  # identical content: idempotent no-op
            fd, tmp = tempfile.mkstemp(dir=str(out_dir), prefix=name + ".", suffix=".tmp")
            with os.fdopen(fd, "w") as fh:
                fh.write(content)
            staged.append((Path(tmp), target))
        for tmp, target in staged:
            os.replace(tmp, target)
    finally:
        for tmp, _ in staged:
            if tmp.exists():
                tmp.unlink()


def run_audit(args) -> tuple[dict, dict[str, str]]:
    """Returns (summary dict, {filename: text}); all-or-nothing before publish."""
    labels_path = Path(args.labels)
    variants_path = Path(args.variants)
    rows = load_labels(labels_path)
    n_variant_rows, n_protein_rows, allele_genomes = load_protein_allele_rows(variants_path)
    clusters = load_cluster_tsv(args.cluster_tsv)
    labels_sha = sha256_file(labels_path)
    comp_of = connected_components(clusters)

    mapped_alleles = sorted(set(comp_of) & set(allele_genomes))
    if not mapped_alleles:
        raise AuditError("cluster TSV shares no allele_id with variants protein-allele rows "
                         "(zero mapping coverage)")
    label_genomes = {row["genome_id"] for row in rows}
    covered_genomes = set().union(*(allele_genomes[a] for a in mapped_alleles)) & label_genomes

    split_names = [s.strip() for s in args.splits.split(",") if s.strip()]
    unknown = [s for s in split_names if s not in ALL_SPLITS]
    if not split_names or unknown:
        raise AuditError(f"unknown split names {unknown}; expected subset of {list(ALL_SPLITS)}")

    split_prov, split_metrics = {}, {}
    cluster_rows, cell_rows = [], []
    for name in split_names:
        split = load_split(Path(args.splits_dir), name, labels_sha, len(rows))
        result = audit_split(name, split, rows, allele_genomes, comp_of)
        split_prov[name] = {
            "npz_path": _display(split["npz_path"]),
            "arrays_sha256": split["arrays_sha256"],
            "labels_sha256_in_npz": labels_sha,
            "labels_sha256_match": True,
        }
        split_metrics[name] = result["metrics"]
        cluster_rows.extend(result["cluster_rows"])
        cell_rows.extend(result["cell_rows"])

    leakage = any(m["leakage_found"] for m in split_metrics.values())
    verdict = ("sensitivity_rerun_worth_considering" if leakage
               else "no_cross_side_95pct_cluster_observed")
    note = ("值得跑敏感性：任一 split 存在跨 train/test 的 95% 连通簇。" if leakage else
            "未发现95%簇跨侧：仅说明本 variants+TSV 映射口径下无共享簇，"
            "不得夸大为全基因组无近重复泄漏。")
    summary = {
        "schema_version": 2,
        "audit": "dedup95_near_duplicate_leakage",
        "provenance": {
            "labels": {"path": _display(labels_path), "sha256": labels_sha, "n_rows": len(rows)},
            "variants": {"path": _display(variants_path),
                         "sha256": sha256_file(variants_path),
                         "n_rows": n_variant_rows,
                         "n_protein_allele_rows": n_protein_rows,
                         "n_unique_alleles": len(allele_genomes)},
            "cluster_tsv": {"path": _display(args.cluster_tsv),
                            "sha256": sha256_file(args.cluster_tsv),
                            "n_pairs": len(clusters),
                            "n_components": len(set(comp_of.values()))},
            "splits_dir": _display(args.splits_dir),
            "splits": split_prov,
        },
        "mapping": {
            "method": "allele_id->genome_id from scripts/17b_embed_alleles.py protein_allele_rows "
                      "(bla + element_subtype=AMR; promoter/POINT excluded); connected components "
                      "over rep/member edges of the 95% TSV",
            "cluster_id": "canonical = lexicographically smallest allele_id in component",
            "unmapped_policy": "label genomes with no TSV-mapped allele form singletons "
                               "(never shared)",
            "n_tsv_alleles_mapped": len(mapped_alleles),
            "n_covered_genomes": len(covered_genomes),
            "frac_covered_genomes": _frac(len(covered_genomes), len(label_genomes)),
            "n_unmapped_label_genomes": len(label_genomes - covered_genomes),
        },
        "splits": split_metrics,
        "operational_guidance": {
            "policy": "operational threshold only; not a scientific determination of leakage severity",
            "rule_any_shared_cluster": "if any split has >=1 shared cluster, a dedup-95 sensitivity "
                                       "rerun is worth considering (值得跑敏感性)",
            "rule_zero_shared_clusters": "record no cross-side 95% cluster observed (未发现95%簇跨侧); "
                                         "do NOT claim genome-wide absence of near-duplicate leakage",
            "any_split_has_shared_cluster": leakage,
            "verdict": verdict,
            "note": note,
        },
        "outputs": {"summary": "summary.json", "per_cluster": "per_cluster.csv",
                    "per_cell": "per_cell.csv"},
    }
    files = {
        "summary.json": json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        "per_cluster.csv": _csv_text(PER_CLUSTER_COLUMNS, cluster_rows),
        "per_cell.csv": _csv_text(PER_CELL_COLUMNS, cell_rows),
    }
    return summary, files


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cluster-tsv", type=Path, required=True,
                    help="native MMseqs2 95% representative/member TSV (allele_id headers)")
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELS)
    ap.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS,
                    help="amrfinder variants CSV; allele_id mapping via 17b_embed_alleles")
    ap.add_argument("--splits-dir", type=Path, default=DEFAULT_SPLITS_DIR)
    ap.add_argument("--splits", default=",".join(ALL_SPLITS))
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    return ap


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        summary, files = run_audit(args)
        publish(Path(args.out_dir), files)
    except AuditError as exc:
        print(f"dedup95_audit: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
