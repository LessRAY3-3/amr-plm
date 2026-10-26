#!/usr/bin/env python3
"""Novel-allele triage recipe: the analysis as a runnable lookup tool.

Given an AMRFinder-style calls CSV, score every genome's carried bla protein
alleles through the three deployed feature families and emit a per-genome
RED/ORANGE/GREEN triage table — the "usable form" artifact of
results/novel_allele_triage/methods.md.

Pipeline (pure lookup; no GPU and no torch anywhere — the embedding cache is
a numpy npz, so the tool runs in environments without torch):

  calls --(17b protein_allele_rows)--> carried bla protein alleles / genome
    (a) presence : gene_symbol in the audit_v3 inventory vocabulary
                   (presence key 'bla_protein:<symbol>', fusion_02
                   convention); OOV alleles flagged ``oov``.
    (b) dllr     : results/fusion_features/allele_dllr_600m.csv lookup —
                   the family reference caliber (WT / nearest-neighbour
                   fallback) is already baked in by fusion_01.
    (c) embedding: results/embeddings/esmc600m_allele.npz lookup; an allele
                   without a cached embedding contributes no embedding cell
                   (a medoid placeholder would fake a GREEN) and is flagged
                   ``emb_medoid_fallback``.
    (d) best     : all three score columns come out; the genome grade is
                   the worst allele x family grade (per-cell best,
                   conservative triage — mirroring the fusion family-split
                   finding that concat under-performs the best single
                   family in 13/16 cells, so we pick the most alarming
                   calibrated cell instead of averaging).

Grading (methods.md §4 caliber; family baselines materialized from the
lookup tables at runtime):

  alert_dllr = -dllr (positive = more unexpected than the family reference);
  alert_emb  = cosine distance of the allele embedding to its family medoid
               (medoid = max mean cosine similarity to family members,
               lexicographic tie-break, same spirit as fusion_01);
  family percentile = empirical CDF of the alert within the in-library
               family baseline, leave-one-out and ref-filtered: the query
               allele is never in its own baseline (methods.md §3/§4 LOO
               caliber), and dllr baseline members with
               ref_identity < REF_IDENTITY_MIN stay out (methods.md §6.6:
               the 8 cross-subfamily remote members);
  pctile >= 0.75 -> RED, >= 0.50 -> ORANGE, else GREEN; empty baseline
               -> N/A cell (ungradable), never a free GREEN.

Genome aggregation: dllr_score / emb_score = max alert over carried alleles
(zero-filled to 0.0 when nothing is scorable, fusion_02 convention);
presence_score = n_oov / n_symbols.

Design note — presence is flag-only in ``best``: the presence vocabulary is
defined from the inventory itself, so any baseline drawn from the inventory
has n_oov == 0 by construction (fusion_02 observed train n_oov ≡ 0). A
presence percentile would be uncalibratable and, under worst-of grading,
would blanket-RED every genome carrying any novel allele — erasing the
dllr/emb ranking this triage exists to provide. ``--model presence``
therefore reports the honest binary rule (any OOV -> RED); ``best`` uses
presence for the score column and the ``oov`` flag only.

Flags (sorted, ';'-joined): oov, dllr_oov, emb_medoid_fallback,
indel_unscored (methods.md §4.4: substitution-only scoring may
underestimate), low_ref_identity (carried allele scored against a
cross-subfamily nearest-neighbour reference, ref_identity < 0.90 —
methods.md §6.6 caveat; OXA subfamilies are the main case),
no_alleles, ungradable, emb_unavailable.

Usage (repo root):
  .venv/bin/python scripts/30_triage_recipe.py \
      --calls data/processed/amrfinder_variants.csv \
      --model best --out results/novel_allele_triage/triage_by_genome.csv
"""
from __future__ import annotations

import argparse
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

from amr_contract import sha256_file

REPO = Path(__file__).resolve().parents[1]
DEFAULT_CALLS = REPO / "data/processed/amrfinder_variants.csv"
DEFAULT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_DLLR = REPO / "results/fusion_features/allele_dllr_600m.csv"
DEFAULT_EMB = REPO / "results/embeddings/esmc600m_allele.npz"
DEFAULT_OUT = REPO / "results/novel_allele_triage/triage_by_genome.csv"

FAMILY_RE = re.compile(r"^(.*)-[0-9][0-9A-Za-z]*$")
MODELS = ("presence", "embedding", "dllr", "best")
OUT_COLUMNS = ["genome_id", "n_alleles", "n_oov", "presence_score",
               "dllr_score", "emb_score", "triage_grade", "flags"]
GRADE_SEVERITY = {"N/A": -1, "GREEN": 0, "ORANGE": 1, "RED": 2}
PCT_RED, PCT_ORANGE = 0.75, 0.50
REF_IDENTITY_MIN = 0.90  # fusion_01 / methods.md §6.6 cross-subfamily caveat


def family_of(allele: str) -> str:
    """'CTX-M-15' -> 'CTX-M'; 'OKP-A-11' -> 'OKP-A'; bare 'CMY' -> 'CMY'."""
    m = FAMILY_RE.match(allele)
    return m.group(1) if m else allele


def load_17b():
    """17b_embed_alleles module (allele_id / protein_allele_rows reuse)."""
    spec = importlib.util.spec_from_file_location(
        "amr_17b_embed_alleles", REPO / "scripts" / "17b_embed_alleles.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ parsing


def parse_calls(calls: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """17b protein_allele_rows over a calls table; minimal schema tolerated.

    Required columns: genome_id, gene_symbol (allele_name is accepted but
    parsing follows gene_symbol, 17b convention). When element_subtype is
    absent (minimal AMRFinder-style export) every row is assumed to be an
    AMR protein-allele call, so the 17b filter applies unchanged.
    """
    need = {"genome_id", "gene_symbol"}
    missing = need - set(calls.columns)
    if missing:
        raise ValueError(f"calls table missing columns {sorted(missing)}")
    frame = calls.copy()
    frame["genome_id"] = frame["genome_id"].astype(str)
    if "element_subtype" not in frame.columns:
        frame["element_subtype"] = "AMR"
    rows = load_17b().protein_allele_rows(frame)
    rows["genome_id"] = rows["genome_id"].astype(str)
    genome_ids = sorted(set(frame["genome_id"]))
    return rows, genome_ids


def carried_by_genome(rows: pd.DataFrame) -> dict[str, list[str]]:
    """genome_id -> sorted unique carried allele_ids."""
    out: dict[str, list[str]] = {}
    for genome, sub in rows.groupby("genome_id"):
        out[str(genome)] = sorted(set(sub["allele_id"].astype(str)))
    return out


def symbols_by_genome(rows: pd.DataFrame) -> dict[str, list[str]]:
    """genome_id -> sorted unique gene_symbols (presence vocab key base)."""
    out: dict[str, list[str]] = {}
    for genome, sub in rows.groupby("genome_id"):
        out[str(genome)] = sorted(set(sub["gene_symbol"].astype(str)))
    return out


def presence_vocab(inventory: pd.DataFrame) -> set[str]:
    """Eligible bla_protein gene_symbols (fusion_02 presence key base)."""
    elig = inventory[
        inventory["call_kind"].astype(str).eq("bla_protein")
        & inventory["feature_eligible"].astype(str).str.lower().eq("true")
    ]
    return set(elig["gene_symbol"].astype(str))


# ------------------------------------------------------------------- lookups


def load_dllr_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    need = {"allele", "gene_family", "dllr"}
    if not need <= set(df.columns):
        raise ValueError(f"dllr table missing columns {sorted(need - set(df.columns))}")
    df = df.copy()
    df["dllr"] = df["dllr"].astype(float)
    df["n_indel"] = (df["n_indel"].astype(int) if "n_indel" in df.columns
                     else np.zeros(len(df), dtype=int))
    df["ref_identity"] = (df["ref_identity"].astype(float)
                          if "ref_identity" in df.columns
                          else np.ones(len(df), dtype=float))
    return df


def dllr_family_baselines(dllr_df: pd.DataFrame) -> dict[str, list[tuple[str, float, float]]]:
    """gene_family -> [(allele, alert, ref_identity)] triples for LOO baselines."""
    out: dict[str, list[tuple[str, float, float]]] = {}
    for r in dllr_df.itertuples(index=False):
        out.setdefault(str(r.gene_family), []).append(
            (str(r.allele), -float(r.dllr), float(r.ref_identity)))
    return out


def dllr_baseline_for(
    baselines: dict[str, list[tuple[str, float, float]]],
    fam: str,
    query: str,
) -> list[float]:
    """LOO, ref-filtered family alert baseline (methods.md §3/§4/§6.6).

    Excludes the query allele itself and every member scored against a
    cross-subfamily reference (ref_identity < REF_IDENTITY_MIN).
    """
    return [alert for allele, alert, ref_ident in baselines.get(fam, [])
            if allele != query and ref_ident >= REF_IDENTITY_MIN]


def cosine_distance(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
    if na == 0.0 or nb == 0.0:
        return 1.0
    return 1.0 - float(np.dot(a, b) / (na * nb))


class EmbStore:
    """Family medoid + per-family LOO distance baseline over an allele npz."""

    def __init__(self, ids: list[str], matrix: np.ndarray):
        self.by_id = {str(a): matrix[i] for i, a in enumerate(ids)}
        members: dict[str, list[str]] = {}
        for allele in sorted(self.by_id):
            members.setdefault(family_of(allele), []).append(allele)
        self.medoid_id: dict[str, str] = {}
        self.medoid_vec: dict[str, np.ndarray] = {}
        self.baseline: dict[str, list[tuple[str, float]]] = {}
        for fam, group in members.items():
            mean_sim = {
                a: (sum(1.0 - cosine_distance(self.by_id[a], self.by_id[b])
                        for b in group if b != a) / max(len(group) - 1, 1))
                for a in group
            }
            top = max(mean_sim.values())
            med = sorted(a for a in group if abs(mean_sim[a] - top) < 1e-12)[0]
            self.medoid_id[fam] = med
            self.medoid_vec[fam] = self.by_id[med]
            self.baseline[fam] = [(a, cosine_distance(self.by_id[a], self.by_id[med]))
                                  for a in group]

    @classmethod
    def from_npz(cls, path: Path) -> EmbStore:
        with np.load(path, allow_pickle=False) as data:
            ids = [str(x) for x in data["ids"]]
            matrix = np.asarray(data["embedding"], dtype=float)
        if matrix.shape[0] != len(ids):
            raise ValueError("npz ids/embedding length mismatch")
        return cls(ids, matrix)

    def has(self, allele: str) -> bool:
        return allele in self.by_id

    def baseline_for(self, fam: str, query: str) -> list[float]:
        """LOO family distance baseline: the query is never in its own baseline."""
        return [dist for allele, dist in self.baseline.get(fam, []) if allele != query]


def empirical_pctile(query: float, baseline: list[float]) -> float:
    """Fraction of baseline strictly below query (methods.md §4 caliber)."""
    n = len(baseline)
    if n == 0:
        return float("nan")
    return sum(1 for b in baseline if b < query) / n


def grade_from_pctile(pctile: float) -> str:
    if pctile != pctile:  # NaN
        return "N/A"
    if pctile >= PCT_RED:
        return "RED"
    if pctile >= PCT_ORANGE:
        return "ORANGE"
    return "GREEN"


def worst_grade(grades: list[str]) -> str:
    return max(grades, key=lambda g: GRADE_SEVERITY[g])


# ------------------------------------------------------------------ triage


def triage_genomes(
    calls: pd.DataFrame,
    vocab: set[str],
    dllr_df: pd.DataFrame,
    emb: EmbStore | None,
    model: str = "best",
) -> pd.DataFrame:
    """Per-genome triage rows for the selected model (all scores reported)."""
    if model not in MODELS:
        raise ValueError(f"unknown model {model!r}; expected one of {MODELS}")
    rows, genome_ids = parse_calls(calls)
    carried = carried_by_genome(rows)
    symbols = symbols_by_genome(rows)

    dllr_map = {
        str(r.allele): (str(r.gene_family), float(r.dllr), int(r.n_indel),
                        float(r.ref_identity))
        for r in dllr_df.itertuples(index=False)
    }
    dllr_baseline = dllr_family_baselines(dllr_df)

    out_rows = []
    for genome in genome_ids:
        alleles = carried.get(genome, [])
        syms = symbols.get(genome, [])
        n_alleles = len(alleles)
        n_oov = sum(1 for s in syms if s not in vocab)
        flags: set[str] = set()
        if n_oov:
            flags.add("oov")
        if n_alleles == 0:
            flags.add("no_alleles")
        if emb is None:
            flags.add("emb_unavailable")

        dllr_cells: list[str] = []
        emb_cells: list[str] = []
        dllr_alerts: list[float] = []
        emb_alerts: list[float] = []
        for allele in alleles:
            if allele in dllr_map:
                fam, dllr, n_indel, ref_ident = dllr_map[allele]
                dllr_alerts.append(-dllr)
                dllr_cells.append(grade_from_pctile(
                    empirical_pctile(-dllr, dllr_baseline_for(dllr_baseline, fam, allele))))
                if n_indel > 0:
                    flags.add("indel_unscored")
                if ref_ident < REF_IDENTITY_MIN:
                    flags.add("low_ref_identity")
            else:
                flags.add("dllr_oov")
            if emb is not None:
                fam = family_of(allele)
                if emb.has(allele):
                    alert = cosine_distance(emb.by_id[allele], emb.medoid_vec[fam])
                    emb_alerts.append(alert)
                    emb_cells.append(grade_from_pctile(
                        empirical_pctile(alert, emb.baseline_for(fam, allele))))
                elif fam in emb.medoid_vec:
                    # medoid proxy would fake a GREEN cell: skip the cell and
                    # flag only (methods.md §4: no score -> ungradable, not calm)
                    flags.add("emb_medoid_fallback")

        presence_score = n_oov / len(syms) if syms else 0.0
        dllr_score = (max(dllr_alerts) + 0.0) if dllr_alerts else 0.0
        emb_score: float = (max(emb_alerts) + 0.0) if emb_alerts else (
            0.0 if emb is not None else float("nan"))

        if n_alleles == 0:
            grade = "N/A"
        elif model == "presence":
            grade = "RED" if n_oov else "GREEN"
        else:
            cells: list[str] = []
            if model in ("dllr", "best"):
                cells.extend(dllr_cells)
            if model in ("embedding", "best"):
                cells.extend(emb_cells)
            if not cells:
                grade = "N/A"
            elif "N/A" in cells:
                # any N/A cell propagates ungradable: a missing cell must not
                # be washed out by worst-of over the remaining graded cells
                grade = "N/A"
            else:
                grade = worst_grade(cells)
            if grade == "N/A":
                flags.add("ungradable")

        out_rows.append({
            "genome_id": genome,
            "n_alleles": n_alleles,
            "n_oov": n_oov,
            "presence_score": presence_score,
            "dllr_score": dllr_score,
            "emb_score": emb_score,
            "triage_grade": grade,
            "flags": ";".join(sorted(flags)),
        })

    frame = pd.DataFrame(out_rows, columns=OUT_COLUMNS)
    frame["_sev"] = frame["triage_grade"].map(GRADE_SEVERITY)
    frame = frame.sort_values(
        ["_sev", "n_oov", "dllr_score", "emb_score", "genome_id"],
        ascending=[False, False, False, False, True],
        na_position="last",
    ).drop(columns="_sev").reset_index(drop=True)
    return frame


# --------------------------------------------------------------------- CLI


def _require(path: Path, what: str, hint: str) -> Path:
    if not path.is_file():
        raise SystemExit(f"{what} not found: {path}\n  regenerate: {hint}")
    return path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", type=Path, default=DEFAULT_CALLS,
                    help="AMRFinder-style calls CSV (genome_id, gene_symbol[, allele_name])")
    ap.add_argument("--model", choices=MODELS, default="best",
                    help="grade source; 'best' = per-cell worst-of dllr+embedding")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY,
                    help="audit_v3 gene_inventory.csv (presence vocabulary)")
    ap.add_argument("--dllr", type=Path, default=DEFAULT_DLLR,
                    help="fusion_01 allele dllr table (family baselines included)")
    ap.add_argument("--emb", type=Path, default=DEFAULT_EMB,
                    help="esmc600m allele embedding npz (optional; N/A when absent)")
    ap.add_argument("--stdout-rows", type=int, default=50,
                    help="max rows printed to stdout (summary always printed)")
    args = ap.parse_args(argv)

    _require(args.calls, "calls table", "run scripts/05_amrfinder_call.py or pass --calls")
    _require(args.inventory, "inventory",
             "scripts/14_build_labels.py -> data/processed/audit_v3/gene_inventory.csv")
    _require(args.dllr, "dllr table",
             "scripts/fusion_01_allele_dllr.py score -> results/fusion_features/allele_dllr_600m.csv")

    calls = pd.read_csv(args.calls, dtype=str, keep_default_na=False)
    inventory = pd.read_csv(args.inventory, dtype=str, keep_default_na=False)
    vocab = presence_vocab(inventory)
    dllr_df = load_dllr_table(args.dllr)
    if args.emb.is_file():
        emb: EmbStore | None = EmbStore.from_npz(args.emb)
        emb_note = f"{len(emb.by_id)} alleles / {len(emb.baseline)} families"
    else:
        emb = None
        emb_note = f"N/A (npz missing: {args.emb})"

    frame = triage_genomes(calls, vocab, dllr_df, emb, model=args.model)

    grade_counts = frame["triage_grade"].value_counts().to_dict()
    flag_tokens: dict[str, int] = {}
    for cell in frame["flags"]:
        for token in filter(None, cell.split(";")):
            flag_tokens[token] = flag_tokens.get(token, 0) + 1
    print(
        f"[30-triage] model={args.model} genomes={len(frame)} "
        f"alleles={int(frame['n_alleles'].sum())} oov_genomes={int((frame['n_oov'] > 0).sum())} "
        f"vocab={len(vocab)} dllr_alleles={len(dllr_df)} emb={emb_note}",
        flush=True,
    )
    print(
        "[30-triage] grades: "
        + " ".join(f"{g}={grade_counts.get(g, 0)}" for g in ("RED", "ORANGE", "GREEN", "N/A")),
        flush=True,
    )
    if flag_tokens:
        print("[30-triage] flags: "
              + " ".join(f"{k}={flag_tokens[k]}" for k in sorted(flag_tokens)), flush=True)
    shown = frame.head(max(args.stdout_rows, 0))
    print(shown.to_string(index=False), flush=True)
    if len(shown) < len(frame):
        print(f"[30-triage] ... {len(frame) - len(shown)} more genomes in --out", flush=True)

    out = args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False, na_rep="N/A")
    digest = sha256_file(out)
    out.with_suffix(".sha256").write_text(f"{digest}  {out.name}\n")
    print(f"[30-triage] wrote {out} sha256={digest}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
