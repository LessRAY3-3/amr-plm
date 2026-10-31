#!/usr/bin/env python3
"""G2 rules baseline (as-executed): RGI/CARD + AMRFinderPlus vs presence heads.

Closes the pre-registered "rules tools" leg of G2 that was never run
(docs/rerun_plan_2026-10-26.md §8.2; known_issues #4). Deterministic rule
calling — no training — on the same 17 G1 PASS cells and the same frozen
genome_clonal split the G2 gate is bound to; paired grouped bootstrap
(B=10,000, BOOT_SEED=42, unit=ST-clone group) of AUROC(rules) − AUROC(presence)
against the presence heads re-fit verbatim from 16_kmer_baseline (the G2
caliber's strongest non-pLM family is presence-logreg on genome_clonal).

Drug-class mapping is declared here up front and exported to
results/rules_baseline/drug_class_mapping.csv; it is derived only from the
tools' own vocabularies (AMRFinder Class/Subclass strings observed across
~/bvbrc_assemblies/amrfinder reports; CARD 4.0.2 ARO "Drug Class" names),
never hand-tuned to outcomes. Two pre-registered variants:

  primary  narrow-spectrum penams (AMRFINDER subclass BETA-LACTAM / CARD
           "penicillin beta-lactam") map to ampicillin only; the
           piperacillin/tazobactam panel drug is predicted only from
           piperacillin-specific evidence.
  sens1    the same broad-penam classes additionally map to
           piperacillin/tazobactam (penam-class expansion sensitivity).

Subcommands (machine in parentheses):
  manifest            (m4air)   genome_clonal test genomes x 17 PASS cells
  rgi-call            (win4070) rgi main Perfect/Strict on each assembly
  rgi-aggregate       (win4070) hits -> genome x drug scores + provenance
  amrfinder-aggregate (win4070) existing per-genome TSVs -> scores + provenance
  spotcheck           (m3)      re-run amrfinder on a small fna subset
  evaluate            (m4air)   metrics + paired bootstrap + provenance + sha256

Usage (repo root):
  python3 scripts/29b_rules_baseline.py manifest
  python3 scripts/29b_rules_baseline.py rgi-call --workers 6 --threads 4
  python3 scripts/29b_rules_baseline.py rgi-aggregate
  python3 scripts/29b_rules_baseline.py amrfinder-aggregate
  python3 scripts/29b_rules_baseline.py spotcheck --limit 12
  .venv/bin/python scripts/29b_rules_baseline.py evaluate --machine m4air
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import glob
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
DEFAULT_G1 = REPO / "data/processed/audit_v3/g1_counts_with_clones.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_SPLIT_CSV = REPO / "data/processed/splits/genome_clonal.csv"
DEFAULT_SPLIT_NPZ = REPO / "data/processed/splits/genome_clonal.npz"
DEFAULT_OUT = REPO / "results/rules_baseline"
DEFAULT_ASSEMBLIES = Path.home() / "bvbrc_assemblies"
DEFAULT_AMRFINDER_REPORTS = DEFAULT_ASSEMBLIES / "amrfinder"
DEFAULT_CARD_LOCAL = Path.home() / "localDB"
N_BOOT = 10_000
BOOT_SEED = 42
DEFAULT_SEEDS = (42, 43, 44)
PRESENCE_MODELS = ("logreg", "rf", "xgb")
RGI_TIMEOUT_S = 900
SPLIT_NAME = "genome_clonal"

PANEL_DRUGS = (
    "ampicillin",
    "piperacillin/tazobactam",
    "cefotaxime",
    "ceftazidime",
    "ceftriaxone",
    "aztreonam",
    "meropenem",
    "imipenem",
    "ertapenem",
    "cefpodoxime",
    "ceftazidime/avibactam",
)
CEPHALOSPORIN_TRIO = ("cefotaxime", "ceftazidime", "ceftriaxone")
CARBAPENEM_TRIO = ("ertapenem", "imipenem", "meropenem")
AMPLICILLIN_ONLY = ("ampicillin",)
PIPTAZO = ("piperacillin/tazobactam",)

# AMRFinder subclass tokens (lowercased, '_'->space) -> panel drugs (primary).
AMRFINDER_TOKEN_MAP: dict[str, tuple[str, ...]] = {
    "beta-lactam": AMPLICILLIN_ONLY,
    "cephalosporin": CEPHALOSPORIN_TRIO,
    "carbapenem": CARBAPENEM_TRIO,
    "monobactam": ("aztreonam",),
    "ampicillin": AMPLICILLIN_ONLY,
    "amoxicillin": AMPLICILLIN_ONLY,
    "amoxicillin-clavulanic acid": AMPLICILLIN_ONLY,
    "piperacillin-tazobactam": PIPTAZO,
    "ticarcillin-clavulanic acid": PIPTAZO,
    "cefotaxime": ("cefotaxime",),
    "ceftazidime": ("ceftazidime",),
    "ceftriaxone": ("ceftriaxone",),
    "cefpodoxime": ("cefpodoxime",),
    "aztreonam": ("aztreonam",),
    "ertapenem": CARBAPENEM_TRIO,
    "imipenem": CARBAPENEM_TRIO,
    "meropenem": CARBAPENEM_TRIO,
    "doripenem": CARBAPENEM_TRIO,
    "biapenem": CARBAPENEM_TRIO,
    "panipenem": CARBAPENEM_TRIO,
    "ceftazidime-avibactam": ("ceftazidime", "ceftazidime/avibactam"),
}
# Tokens deliberately unmapped (no G1 panel drug): cefiderocol, ceftibuten,
# ceftibuten-avibactam, taniborbactam, anything absent from the dict above.
AMRFINDER_SENS1_TOKENS: dict[str, tuple[str, ...]] = {
    "beta-lactam": PIPTAZO,
}

# CARD ARO "Drug Class" names (verbatim, lowercase) -> panel drugs (primary).
RGI_CLASS_MAP: dict[str, tuple[str, ...]] = {
    "carbapenem": CARBAPENEM_TRIO,
    "cephalosporin": CEPHALOSPORIN_TRIO,
    "monobactam": ("aztreonam",),
    "penicillin beta-lactam": AMPLICILLIN_ONLY,
}
RGI_SENS1_CLASSES: dict[str, tuple[str, ...]] = {
    "penicillin beta-lactam": PIPTAZO,
}
# RGI "Antibiotic" column, when populated, matched as an exact drug token.
RGI_ANTIBIOTIC_TOKEN_MAP: dict[str, tuple[str, ...]] = {
    "ampicillin": AMPLICILLIN_ONLY,
    "cefotaxime": ("cefotaxime",),
    "ceftazidime": ("ceftazidime",),
    "ceftriaxone": ("ceftriaxone",),
    "cefpodoxime": ("cefpodoxime",),
    "aztreonam": ("aztreonam",),
    "meropenem": ("meropenem",),
    "imipenem": ("imipenem",),
    "ertapenem": ("ertapenem",),
    "piperacillin": PIPTAZO,
    "piperacillin-tazobactam": PIPTAZO,
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sha256_sidecar(path: Path) -> Path:
    sidecar = path.with_name(path.name + ".sha256")
    sidecar.write_text(f"{sha256_file(path)}  {path.name}\n")
    return sidecar


def load_script(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pass_cells(g1_path: Path) -> list[dict]:
    with open(g1_path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["verdict"].startswith("PASS")]
    return sorted(rows, key=lambda r: (r["species"], r["drug"]))


def normalize_token(token: str) -> str:
    return re.sub(r"\s+", " ", token.strip().lower().replace("_", " "))


def mapping_rows() -> list[dict]:
    rows = []
    for token, drugs in sorted(AMRFINDER_TOKEN_MAP.items()):
        extra = AMRFINDER_SENS1_TOKENS.get(token, ())
        rows.append({
            "tool": "amrfinderplus",
            "source_field": "Class/Subclass token (slash-split, underscore->space)",
            "source_term": token,
            "drugs_primary": "|".join(drugs),
            "drugs_sens1": "|".join(sorted(set(drugs) | set(extra))),
            "rationale": "declared expansion; unmapped panel drugs stay S",
        })
    for token in sorted(AMRFINDER_SENS1_TOKENS):
        if token not in AMRFINDER_TOKEN_MAP:
            rows.append({
                "tool": "amrfinderplus",
                "source_field": "Class/Subclass token (slash-split, underscore->space)",
                "source_term": token,
                "drugs_primary": "",
                "drugs_sens1": "|".join(AMRFINDER_SENS1_TOKENS[token]),
                "rationale": "sens1-only expansion",
            })
    for cls, drugs in sorted(RGI_CLASS_MAP.items()):
        extra = RGI_SENS1_CLASSES.get(cls, ())
        rows.append({
            "tool": "rgi",
            "source_field": "Drug Class (ARO name)",
            "source_term": cls,
            "drugs_primary": "|".join(drugs),
            "drugs_sens1": "|".join(sorted(set(drugs) | set(extra))),
            "rationale": "CARD class granularity; no generation-specific cephalosporin class",
        })
    for token, drugs in sorted(RGI_ANTIBIOTIC_TOKEN_MAP.items()):
        rows.append({
            "tool": "rgi",
            "source_field": "Antibiotic (ARO name, when populated)",
            "source_term": token,
            "drugs_primary": "|".join(drugs),
            "drugs_sens1": "|".join(drugs),
            "rationale": "specific-drug evidence",
        })
    rows.append({
        "tool": "both",
        "source_field": "row filter",
        "source_term": "amrfinder Type==AMR (AMR/POINT/POINT_DISRUPT); "
                       "rgi Cut_Off in Perfect/Strict (default, no --include_loose)",
        "drugs_primary": "",
        "drugs_sens1": "",
        "rationale": "STRESS rows and Loose hits excluded a priori",
    })
    return rows


def amrfinder_subclass_drugs(subclass: str, sens1: bool) -> set[str]:
    drugs: set[str] = set()
    for raw in subclass.split("/"):
        token = normalize_token(raw)
        drugs.update(AMRFINDER_TOKEN_MAP.get(token, ()))
        if sens1:
            drugs.update(AMRFINDER_SENS1_TOKENS.get(token, ()))
    return drugs & set(PANEL_DRUGS)


def rgi_row_drugs(row: dict, sens1: bool) -> set[str]:
    drugs: set[str] = set()
    raw_classes = row.get("drug_class") or row.get("Drug Class") or ""
    raw_abx = row.get("antibiotic") or row.get("Antibiotic") or ""
    for raw in raw_classes.split(";"):
        token = normalize_token(raw)
        drugs.update(RGI_CLASS_MAP.get(token, ()))
        if sens1:
            drugs.update(RGI_SENS1_CLASSES.get(token, ()))
    abx = normalize_token(raw_abx)
    drugs.update(RGI_ANTIBIOTIC_TOKEN_MAP.get(abx, ()))
    return drugs & set(PANEL_DRUGS)


def cmd_manifest(args) -> int:
    labels_path = Path(args.labels)
    with open(labels_path, newline="") as fh:
        labels = [r for r in csv.DictReader(fh) if r["holdout_reason"] == ""]
    cells = {(r["species"], r["drug"]) for r in pass_cells(Path(args.g1))}
    with open(args.split_csv, newline="") as fh:
        split_rows = [r for r in csv.DictReader(fh) if r["split"] == "test"]
    test_genomes = {r["genome_id"]: r for r in split_rows}
    needed: dict[str, dict] = {}
    n_cell_rows = 0
    for r in labels:
        key = (r["species"], r["drug"])
        if key not in cells or r["genome_id"] not in test_genomes:
            continue
        n_cell_rows += 1
        g = r["genome_id"]
        if g not in needed:
            srow = test_genomes[g]
            needed[g] = {
                "genome_id": g,
                "species": r["species"],
                "group_id": srow["group_id"],
                "split": SPLIT_NAME,
            }
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = out_dir / "manifest_test_genomes.csv"
    with open(manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["genome_id", "species", "group_id", "split"])
        w.writeheader()
        for g in sorted(needed):
            w.writerow(needed[g])
    mapping = out_dir / "drug_class_mapping.csv"
    rows = mapping_rows()
    with open(mapping, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    write_sha256_sidecar(manifest)
    write_sha256_sidecar(mapping)
    meta = {
        "created": utc_now(),
        "split": SPLIT_NAME,
        "cells": len(cells),
        "cell_label_rows": n_cell_rows,
        "test_genomes": len(needed),
        "labels_sha256": sha256_file(labels_path),
        "g1_sha256": sha256_file(Path(args.g1)),
        "split_csv_sha256": sha256_file(Path(args.split_csv)),
        "mapping_rows": len(rows),
        "panel_drugs": list(PANEL_DRUGS),
    }
    (out_dir / "manifest_meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps(meta, indent=1))
    return 0


def _run_rgi_one(genome_id: str, fna: Path, out_dir: Path, threads: int,
                 card_local: Path) -> tuple[str, str]:
    prefix = out_dir / genome_id
    done = out_dir / f"{genome_id}.txt"
    if done.is_file() and done.stat().st_size > 0:
        return genome_id, "skip"
    if not fna.is_file():
        return genome_id, "missing_fna"
    env = dict(os.environ)
    env["PATH"] = str(Path.home() / "miniforge3/envs/amr/bin") + os.pathsep + env.get("PATH", "")
    tmpdir = out_dir / f"tmp_{genome_id}"
    tmpdir.mkdir(exist_ok=True)
    try:
        proc = subprocess.run(
            ["rgi", "main", "-i", str(fna), "-o", str(prefix), "-t", "contig",
             "-a", "DIAMOND", "-n", str(threads), "--local"],
            cwd=str(card_local.parent), env=env, capture_output=True, text=True,
            timeout=RGI_TIMEOUT_S,
        )
        if proc.returncode != 0 or not done.is_file():
            tail = (proc.stderr or proc.stdout or "")[-500:]
            return genome_id, f"fail_rc{proc.returncode}:{tail}"
        return genome_id, "ok"
    except subprocess.TimeoutExpired:
        return genome_id, "timeout"
    finally:
        for junk in glob.glob(str(out_dir / f"{genome_id}.fna.temp*")):
            try:
                os.remove(junk)
            except OSError:
                pass
        for junk in glob.glob(str(out_dir / f"{genome_id}.temp*")):
            try:
                os.remove(junk)
            except OSError:
                pass
        shutil.rmtree(tmpdir, ignore_errors=True)


def cmd_rgi_call(args) -> int:
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(args.manifest, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assemblies = Path(args.assemblies)
    log_path = Path(args.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    results: dict[str, str] = {}
    start = time.time()
    with open(log_path, "a") as log:
        log.write(f"[{utc_now()}] rgi-call start genomes={len(rows)} "
                  f"workers={args.workers} threads={args.threads}\n")
        log.flush()
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {
                pool.submit(_run_rgi_one, r["genome_id"],
                            assemblies / f"{r['genome_id']}.fna", out_dir,
                            args.threads, Path(args.card_local)): r["genome_id"]
                for r in rows
            }
            for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                gid, status = fut.result()
                results[gid] = status
                if i % 50 == 0 or status not in ("ok", "skip"):
                    log.write(f"[{utc_now()}] {i}/{len(rows)} {gid} {status[:200]}\n")
                    log.flush()
    failed = {g: s for g, s in results.items() if s not in ("ok", "skip")}
    summary = {
        "finished": utc_now(),
        "elapsed_s": round(time.time() - start, 1),
        "n_genomes": len(rows),
        "n_ok": sum(1 for s in results.values() if s == "ok"),
        "n_skip": sum(1 for s in results.values() if s == "skip"),
        "n_failed": len(failed),
        "failed_sample": dict(list(failed.items())[:10]),
    }
    (out_dir / "rgi_call_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    with open(log_path, "a") as log:
        log.write(f"[{utc_now()}] rgi-call done {json.dumps(summary)}\n")
    print(json.dumps(summary, indent=1))
    return 1 if failed else 0


def _tool_version(cmd: list[str], cwd: Path | None = None) -> str:
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60, cwd=cwd)
        return (proc.stdout or proc.stderr or "").strip()[-400:]
    except Exception as exc:  # noqa: BLE001 - provenance capture must not crash
        return f"unavailable: {exc}"


def _aggregate_hits(
    tool: str,
    per_genome_hits,
    manifest_rows: list[dict],
) -> tuple[list[dict], dict]:
    """per_genome_hits: genome_id -> iterable of (row_dict-like accessor)."""
    preds: list[dict] = []
    unmapped_terms: dict[str, int] = {}
    missing: list[str] = []
    for r in manifest_rows:
        g = r["genome_id"]
        hits = per_genome_hits.get(g)
        if hits is None:
            missing.append(g)
            continue
        for variant, extra_tokens in (("primary", None), ("sens1", "sens1")):
            drugs: set[str] = set()
            evidence: dict[str, list[str]] = {}
            for row in hits:
                if tool == "amrfinderplus":
                    got = amrfinder_subclass_drugs(row["subclass"], sens1=extra_tokens is not None)
                    term = row["subclass"]
                else:
                    got = rgi_row_drugs(row, sens1=extra_tokens is not None)
                    term = row.get("drug_class", "")
                for d in got:
                    drugs.add(d)
                    evidence.setdefault(d, []).append(term)
            for d in sorted(drugs):
                preds.append({
                    "tool": tool,
                    "variant": variant,
                    "genome_id": g,
                    "species": r["species"],
                    "drug": d,
                    "score": 1.0,
                    "n_evidence": len(evidence[d]),
                    "evidence_sample": ";".join(sorted(set(evidence[d]))[:5]),
                })
    stats = {
        "n_manifest": len(manifest_rows),
        "n_covered": len(manifest_rows) - len(missing),
        "n_missing": len(missing),
        "missing_sample": missing[:10],
        "unmapped_terms_sample": dict(list(unmapped_terms.items())[:20]),
    }
    return preds, stats


def _scan_amrfinder_reports(reports_dir: Path, wanted: set[str]) -> dict[str, list[dict]]:
    hits: dict[str, list[dict]] = {}
    for g in sorted(wanted):
        fp = reports_dir / f"{g}.tsv"
        if not fp.is_file():
            continue
        rows = []
        with open(fp, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("Type") != "AMR":
                    continue
                rows.append({
                    "subclass": row.get("Subclass", ""),
                    "class": row.get("Class", ""),
                    "symbol": row.get("Element symbol", ""),
                    "subtype": row.get("Subtype", ""),
                })
        hits[g] = rows
    return hits


def cmd_amrfinder_aggregate(args) -> int:
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(args.manifest, newline="") as fh:
        manifest_rows = list(csv.DictReader(fh))
    wanted = {r["genome_id"] for r in manifest_rows}
    reports_dir = Path(args.reports)
    hits = _scan_amrfinder_reports(reports_dir, wanted)
    preds, stats = _aggregate_hits("amrfinderplus", hits, manifest_rows)
    preds_path = out_dir / "preds_amrfinderplus.csv"
    fields = ["tool", "variant", "genome_id", "species", "drug", "score",
              "n_evidence", "evidence_sample"]
    with open(preds_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(preds)
    write_sha256_sidecar(preds_path)
    db_version = _tool_version(
        [str(Path.home() / "miniforge3/envs/amr/bin/amrfinder"), "--database_version"])
    software = _tool_version(
        [str(Path.home() / "miniforge3/envs/amr/bin/amrfinder"), "--version"])
    prov = {
        "created": utc_now(),
        "tool": "AMRFinderPlus",
        "software_version": software,
        "database_version_output": db_version,
        "reports_dir": str(reports_dir),
        "n_reports_in_dir": len(list(reports_dir.glob("*.tsv"))),
        "aggregate_stats": stats,
        "preds_sha256": sha256_file(preds_path),
        "manifest_sha256": sha256_file(Path(args.manifest)),
        "reports_mtime_newest": max(
            (p.stat().st_mtime for p in reports_dir.glob("*.tsv")), default=0),
    }
    (out_dir / "amrfinder_aggregate_provenance.json").write_text(
        json.dumps(prov, indent=1) + "\n")
    print(json.dumps({**stats, "n_pred_rows": len(preds)}, indent=1))
    if args.compare:
        keep = set(args.compare_genomes.split(",")) if args.compare_genomes else None
        return _compare_preds(preds_path, Path(args.compare), genomes=keep)
    return 1 if stats["n_missing"] else 0


def _read_rgi_txt(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        rows = []
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Cut_Off") not in ("Perfect", "Strict"):
                continue
            rows.append({
                "cut_off": row.get("Cut_Off", ""),
                "best_hit_aro": row.get("Best_Hit_ARO", ""),
                "drug_class": row.get("Drug Class", ""),
                "antibiotic": row.get("Antibiotic", ""),
                "model_type": row.get("Model_type", ""),
            })
        return rows


def cmd_rgi_aggregate(args) -> int:
    out_dir = Path(args.out)
    with open(args.manifest, newline="") as fh:
        manifest_rows = list(csv.DictReader(fh))
    hits: dict[str, list[dict]] = {}
    missing = []
    for r in manifest_rows:
        g = r["genome_id"]
        fp = out_dir / "rgi_raw" / f"{g}.txt"
        if not fp.is_file():
            missing.append(g)
            continue
        hits[g] = _read_rgi_txt(fp)
    preds, stats = _aggregate_hits("rgi", hits, manifest_rows)
    stats["missing"] = missing
    preds_path = out_dir / "preds_rgi.csv"
    fields = ["tool", "variant", "genome_id", "species", "drug", "score",
              "n_evidence", "evidence_sample"]
    with open(preds_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(preds)
    write_sha256_sidecar(preds_path)
    card_json = Path(args.card_local) / "card.json"
    prov = {
        "created": utc_now(),
        "tool": "RGI",
        "rgi_version": _tool_version(
            [str(Path.home() / "miniforge3/envs/amr/bin/rgi"), "main", "--version"]),
        "rgi_database_version": _tool_version(
            [str(Path.home() / "miniforge3/envs/amr/bin/rgi"), "database", "-v"],
            cwd=str(Path(args.card_local).parent)),
        "card_json_sha256": sha256_file(card_json) if card_json.is_file() else None,
        "card_loaded_databases": json.loads(
            (Path(args.card_local) / "loaded_databases.json").read_text()),
        "cut_offs": ["Perfect", "Strict"],
        "aggregate_stats": stats,
        "preds_sha256": sha256_file(preds_path),
        "manifest_sha256": sha256_file(Path(args.manifest)),
    }
    (out_dir / "rgi_aggregate_provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    print(json.dumps({**stats, "n_pred_rows": len(preds)}, indent=1))
    return 1 if stats["n_missing"] else 0


def cmd_spotcheck(args) -> int:
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    amrfinder = Path.home() / "miniforge3/envs/amr/bin/amrfinder"
    env = dict(os.environ)
    env["CONDA_PREFIX"] = str(Path.home() / "miniforge3/envs/amr")
    with open(args.manifest, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if args.genomes:
        keep = set(args.genomes.split(","))
        rows = [r for r in rows if r["genome_id"] in keep]
    rows = rows[: args.limit] if args.limit else rows
    org = {"Escherichia coli": "Escherichia",
           "Klebsiella pneumoniae": "Klebsiella_pneumoniae"}
    done, failed = [], []
    for r in rows:
        g, sp = r["genome_id"], r["species"]
        fna = Path(args.assemblies) / f"{g}.fna"
        dst = out_dir / f"{g}.tsv"
        if dst.is_file():
            done.append(g)
            continue
        if not fna.is_file():
            failed.append((g, "missing_fna"))
            continue
        tmp = out_dir / f"{g}.tsv.tmp"
        proc = subprocess.run(
            [str(amrfinder), "-n", str(fna), "-O", org[sp], "--threads",
             str(args.threads), "-o", str(tmp)],
            env=env, capture_output=True, text=True, timeout=RGI_TIMEOUT_S)
        if proc.returncode != 0 or not tmp.is_file():
            failed.append((g, f"rc{proc.returncode}"))
            continue
        os.replace(tmp, dst)
        done.append(g)
    summary = {"created": utc_now(), "n_done": len(done), "failed": failed,
               "genomes": done}
    (out_dir / "spotcheck_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))
    return 1 if failed else 0


def _compare_preds(new_preds: Path, reference: Path, genomes: set[str] | None = None) -> int:
    def load(path):
        acc: dict[tuple[str, str, str], set] = {}
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row["variant"] != "primary":
                    continue
                if genomes is not None and row["genome_id"] not in genomes:
                    continue
                acc.setdefault((row["genome_id"], row["drug"], row["tool"]), set()).add(
                    row["score"])
        return acc
    new, ref = load(new_preds), load(reference)
    keys = set(new) | set(ref)
    agree = sum(1 for k in keys if new.get(k, {"0.0"}) == ref.get(k, {"0.0"}))
    print(json.dumps({"compare_keys": len(keys), "agree": agree,
                      "disagree": len(keys) - agree}, indent=1))
    return 0 if agree == len(keys) else 1


def cmd_evaluate(args) -> int:
    m16 = load_script("amr_16_kmer", REPO / "scripts/16_kmer_baseline.py")
    import numpy as np
    from sklearn.feature_extraction import DictVectorizer

    out_dir = Path(args.out)
    labels_path = Path(args.labels)
    labels, _ = m16.split_module().load_labels(labels_path)
    label_sha = sha256_file(labels_path)
    sp, contract = m16.verified_split(Path(args.split_npz), labels, label_sha)
    cells = pass_cells(Path(args.g1))
    inventory = pd_read_csv(DEFAULT_INVENTORY)
    records = m16.feature_records(inventory)

    preds: dict[tuple[str, str], dict[tuple[str, str], float]] = {}
    for tool, path in (("rgi", args.preds_rgi), ("amrfinderplus", args.preds_amrfinder)):
        for variant in ("primary", "sens1"):
            table: dict[tuple[str, str], float] = {}
            with open(path, newline="") as fh:
                for row in csv.DictReader(fh):
                    if row["variant"] != variant:
                        continue
                    table[(row["genome_id"], row["drug"])] = float(row["score"])
            preds[(tool, variant)] = table

    metrics_rows: list[dict] = []
    delta_rows: list[dict] = []
    seeds = DEFAULT_SEEDS
    for cell in cells:
        species, drug = cell["species"], cell["drug"]
        idx = np.flatnonzero(labels.species.eq(species) & labels.drug.eq(drug))
        te = sp["test_idx"][np.isin(sp["test_idx"], idx)]
        tr = sp["train_idx"][np.isin(sp["train_idx"], idx)]
        if len(te) == 0:
            for tool in ("rgi", "amrfinderplus"):
                metrics_rows.append({"tool": tool, "variant": "primary",
                                     "species": species, "drug": drug,
                                     "n_test": 0, "status": "NO_TEST_ROWS"})
            continue
        y_tr = labels.iloc[tr].sir.eq("R").to_numpy(dtype=int)
        y_te = labels.iloc[te].sir.eq("R").to_numpy(dtype=int)
        tr_genomes = labels.iloc[tr].genome_id.tolist()
        te_genomes = labels.iloc[te].genome_id.tolist()
        groups = sp["group_ids"][te]
        single_class = len(set(y_te)) < 2
        vectorizer = DictVectorizer(sparse=True)
        x_tr = vectorizer.fit_transform([records.get(g, {}) for g in tr_genomes])
        x_te = vectorizer.transform([records.get(g, {}) for g in te_genomes])
        presence_scores = {}
        if not single_class and x_tr.shape[1] > 0:
            for model in PRESENCE_MODELS:
                scores = m16._seed_scores(model, x_tr, y_tr, x_te, seeds)
                presence_scores[model] = np.mean(np.stack(scores), axis=0)
        for tool in ("rgi", "amrfinderplus"):
            for variant in ("primary", "sens1"):
                table = preds[(tool, variant)]
                y_rules = np.array(
                    [table.get((g, drug), 0.0) for g in te_genomes], dtype=float)
                n_missing = sum(1 for g in te_genomes if (g, drug) not in table)
                summary = {
                    "split": SPLIT_NAME,
                    "species": species,
                    "drug": drug,
                    "tool": tool,
                    "variant": variant,
                    "n_train": int(len(tr)),
                    "n_test": int(len(te)),
                    "n_test_R": int(y_te.sum()),
                    "n_test_S": int(len(te) - y_te.sum()),
                    "n_genomes_no_rule_hit": int(n_missing),
                    "labels_sha256": label_sha,
                }
                if single_class:
                    metrics_rows.append({**summary, "auroc": None, "auprc": None,
                                         "mcc": None,
                                         "status": "SINGLE_CLASS_TEST"})
                    delta_rows.append({**summary, "presence_model": "logreg",
                                       "status": "SINGLE_CLASS_TEST"})
                    continue
                auroc = float(m16.metric_fn("auroc", y_te, y_rules))
                auprc = float(m16.metric_fn("auprc", y_te, y_rules))
                mcc = float(m16.metric_fn("mcc", y_te, y_rules, 0.5))
                metrics_rows.append({**summary, "auroc": auroc, "auprc": auprc,
                                     "mcc": mcc, "status": "OK"})
                for pm in PRESENCE_MODELS:
                    if pm not in presence_scores:
                        delta_rows.append({**summary, "presence_model": pm,
                                           "status": "PRESENCE_UNAVAILABLE"})
                        continue
                    p = presence_scores[pm]
                    point, lo, hi = m16.paired_bootstrap_delta(
                        y_te, y_rules, p, "auroc", n_boot=args.n_boot,
                        seed=m16.BOOT_SEED, groups=groups)
                    delta_rows.append({
                        **summary, "presence_model": pm,
                        "auroc_rules": auroc,
                        "auroc_presence": float(m16.metric_fn("auroc", y_te, p)),
                        "delta_auroc": float(point),
                        "delta_ci_lo": float(lo),
                        "delta_ci_hi": float(hi),
                        "bootstrap_unit": str(contract.get("group_key", "")),
                        "status": "OK",
                    })
    out_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = out_dir / "metrics_rules.csv"
    delta_path = out_dir / "paired_delta_rules_vs_presence.csv"
    _write_csv(metrics_path, metrics_rows)
    _write_csv(delta_path, delta_rows)
    write_sha256_sidecar(metrics_path)
    write_sha256_sidecar(delta_path)
    headline = _headline(metrics_rows, delta_rows)
    (out_dir / "headline_summary.json").write_text(json.dumps(headline, indent=1) + "\n")
    prov = {
        "created": utc_now(),
        "machine": args.machine,
        "split": SPLIT_NAME,
        "labels_sha256": label_sha,
        "split_contract_sha256": sha256_file(Path(args.split_npz).with_suffix(".json")),
        "split_arrays_sha256_check": contract.get("arrays_sha256"),
        "mapping_sha256": sha256_file(out_dir / "drug_class_mapping.csv"),
        "manifest_sha256": sha256_file(out_dir / "manifest_test_genomes.csv"),
        "preds_rgi_sha256": sha256_file(Path(args.preds_rgi)),
        "preds_amrfinder_sha256": sha256_file(Path(args.preds_amrfinder)),
        "n_boot": args.n_boot,
        "boot_seed": m16.BOOT_SEED,
        "seeds": list(seeds),
        "presence_models": list(PRESENCE_MODELS),
        "script_sha256": sha256_file(Path(__file__)),
        "g2_strongest_presence_head_caliber": "presence logreg (clonal median strongest, 2026-10-15)",
        "rgi_provenance": _read_json(out_dir / "rgi_aggregate_provenance.json"),
        "amrfinder_provenance": _read_json(out_dir / "amrfinder_aggregate_provenance.json"),
    }
    prov_path = out_dir / "provenance.json"
    prov_path.write_text(json.dumps(prov, indent=1) + "\n")
    for p in (prov_path, out_dir / "headline_summary.json"):
        write_sha256_sidecar(p)
    print(json.dumps(headline, indent=1))
    return 0


def _read_json(path: Path):
    try:
        return json.loads(path.read_text())
    except FileNotFoundError:
        return None


def pd_read_csv(path: Path):
    import pandas as pd

    return pd.read_csv(path, dtype=str, keep_default_na=False)


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        path.write_text("")
        return
    fields: list[str] = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def _headline(metrics_rows: list[dict], delta_rows: list[dict]) -> dict:
    import numpy as np

    out: dict = {"generated": utc_now(), "tools": {}}
    for tool in ("rgi", "amrfinderplus"):
        for variant in ("primary", "sens1"):
            sel = [r for r in metrics_rows
                   if r["tool"] == tool and r["variant"] == variant
                   and r.get("status") == "OK"]
            if not sel:
                continue
            aurocs = [r["auroc"] for r in sel]
            dsel = [r for r in delta_rows
                    if r["tool"] == tool and r["variant"] == variant
                    and r["presence_model"] == "logreg" and r.get("status") == "OK"]
            out["tools"][f"{tool}:{variant}"] = {
                "n_cells_ok": len(sel),
                "auroc_median": float(np.median(aurocs)),
                "auroc_min": float(np.min(aurocs)),
                "auroc_max": float(np.max(aurocs)),
                "n_single_class_test": sum(
                    1 for r in metrics_rows
                    if r["tool"] == tool and r["variant"] == variant
                    and r.get("status") == "SINGLE_CLASS_TEST"),
                "delta_vs_presence_logreg": {
                    "n_eval": len(dsel),
                    "n_ci_lo_gt_0": sum(1 for r in dsel if r["delta_ci_lo"] > 0),
                    "n_ci_hi_lt_0": sum(1 for r in dsel if r["delta_ci_hi"] < 0),
                    "n_equiv": sum(
                        1 for r in dsel if r["delta_ci_lo"] <= 0 <= r["delta_ci_hi"]),
                    "delta_median": float(np.median(
                        [r["delta_auroc"] for r in dsel])) if dsel else None,
                },
            }
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("manifest")
    p.add_argument("--labels", default=str(DEFAULT_LABELS))
    p.add_argument("--g1", default=str(DEFAULT_G1))
    p.add_argument("--split-csv", default=str(DEFAULT_SPLIT_CSV))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.set_defaults(fn=cmd_manifest)

    p = sub.add_parser("rgi-call")
    p.add_argument("--manifest", default=str(DEFAULT_OUT / "manifest_test_genomes.csv"))
    p.add_argument("--assemblies", default=str(DEFAULT_ASSEMBLIES))
    p.add_argument("--out", default=str(DEFAULT_OUT / "rgi_raw"))
    p.add_argument("--card-local", default=str(DEFAULT_CARD_LOCAL))
    p.add_argument("--log", default=str(REPO / "logs/rules_baseline_rgi.log"))
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--threads", type=int, default=4)
    p.set_defaults(fn=cmd_rgi_call)

    p = sub.add_parser("rgi-aggregate")
    p.add_argument("--manifest", default=str(DEFAULT_OUT / "manifest_test_genomes.csv"))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--card-local", default=str(DEFAULT_CARD_LOCAL))
    p.set_defaults(fn=cmd_rgi_aggregate)

    p = sub.add_parser("amrfinder-aggregate")
    p.add_argument("--manifest", default=str(DEFAULT_OUT / "manifest_test_genomes.csv"))
    p.add_argument("--reports", default=str(DEFAULT_AMRFINDER_REPORTS))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--compare", help="optional preds csv to compare against")
    p.add_argument("--compare-genomes",
                   help="comma list restricting --compare to these genome_ids")
    p.set_defaults(fn=cmd_amrfinder_aggregate)

    p = sub.add_parser("spotcheck")
    p.add_argument("--manifest", default=str(DEFAULT_OUT / "manifest_test_genomes.csv"))
    p.add_argument("--assemblies", default=str(DEFAULT_ASSEMBLIES))
    p.add_argument("--out", default=str(DEFAULT_OUT / "spotcheck_m3"))
    p.add_argument("--genomes", help="comma list; overrides manifest order")
    p.add_argument("--limit", type=int, default=12)
    p.add_argument("--threads", type=int, default=4)
    p.set_defaults(fn=cmd_spotcheck)

    p = sub.add_parser("evaluate")
    p.add_argument("--labels", default=str(DEFAULT_LABELS))
    p.add_argument("--g1", default=str(DEFAULT_G1))
    p.add_argument("--split-npz", default=str(DEFAULT_SPLIT_NPZ))
    p.add_argument("--preds-rgi", default=str(DEFAULT_OUT / "preds_rgi.csv"))
    p.add_argument("--preds-amrfinder",
                   default=str(DEFAULT_OUT / "preds_amrfinderplus.csv"))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    p.add_argument("--machine", default="m4air")
    p.set_defaults(fn=cmd_evaluate)

    args = ap.parse_args(argv)
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
