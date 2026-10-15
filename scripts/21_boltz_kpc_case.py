"""Stage 7 independent evidence line: Boltz-2 relative affinities for
KPC-family variants x ligand-set complexes (boltz-community, MPS on m3).

Builds variant sequences from the KPC-2 reference + variants_json (sequential
positions; Ambler D179Y == sequential D178Y per scripts/08_ambler_map.py), then
runs `boltz predict` per (allele, ligand_set) with a fixed seed and
--diffusion_samples {samples} for both structure and affinity stages, collects
the affinity value(s) and per-sample ipTM from the confidence jsons, and writes
summary.csv + structures/*.cif.

Ligand specification priority (no invented SMILES):
  1. boltz built-in CCD library (~/.boltz/mols), verified against PubChem/RCSB:
     avibactam = CCD FYG, meropenem = CCD MEM.
  2. free ceftazidime is absent from the PDB CCD (only CAZ = ACYLATED
     ceftazidime, RYE = hydrolyzed ceftazidime), so it is specified by the
     PubChem PUG SMILES (CID 5481173) vendored below with provenance; the
     script re-checks PubChem at runtime when the network allows and records
     which path was used.
  3. if neither is obtainable the job is blocked and reported, never invented.

OOD declaration (written into every summary row and metadata): the Boltz-2
affinity head was trained on non-covalent binders, while avibactam is a
covalent inhibitor and ceftazidime/meropenem are hydrolyzable beta-lactams
(covalent acyl-enzyme mechanism). Readout is restricted to WT-relative
delta-affinity + ipTM; absolute values are not comparable to experiment.

Lazy-dependency discipline: stdlib only at module level (CI-parity tests run
without torch/rdkit/yaml). Boltz itself is invoked as a subprocess CLI, never
imported.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import http.client
import io
import json
import os
import ssl
import statistics
import subprocess
import sys
import tarfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import urlopen

REPO = Path(__file__).resolve().parents[1]
DEFAULT_EXCLUSION_CSV = REPO / "data" / "processed" / "study_b_d179y_exclusion.csv"
DEFAULT_LABELS_CSV = REPO / "data" / "processed" / "bla_variant_labels.csv"
DEFAULT_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
DEFAULT_OUT = REPO / "results" / "boltz2_kpc_case"
DEFAULT_LOG = REPO / "logs" / "boltz2_kpc_case_run.log"

# scripts/08_ambler_map.py anchor: KPC-2 sequential position 178 is D and the
# literature Omega-loop Ambler D179Y corresponds to sequential D178Y.
WT_REFERENCE_ALLELE = "KPC-2"
AMBLER_D179Y_SEQUENTIAL = (178, "D", "Y")
KPC3_RULE_ALLELE = "KPC-3"

OOD_NOTE = (
    "OOD: boltz-2 affinity head trained on non-covalent binders; avibactam is a "
    "covalent inhibitor and ceftazidime/meropenem are hydrolyzable beta-lactams "
    "(covalent acyl-enzyme mechanism). Interpret only WT-relative delta_affinity "
    "+ ipTM; do not compare absolute values to experiment."
)

# PubChem PUG fetch (2026-10-15, from m4air; m3 cannot resolve
# pubchem.ncbi.nlm.nih.gov). Field returned by
# .../property/CanonicalSMILES,IsomericSMILES,InChIKey/JSON is "SMILES"
# (isomeric, stereo + charges explicit).
CEFTAZIDIME_SMILES = (
    "CC(C)(C(=O)O)O/N=C(/C1=CSC(=N1)N)\\C(=O)N[C@H]2[C@@H]3N(C2=O)"
    "C(=C(CS3)C[N+]4=CC=CC=C4)C(=O)[O-]"
)
CEFTAZIDIME_PROVENANCE = {
    "source": "pubchem_pug_rest",
    "url": (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/ceftazidime/"
        "property/CanonicalSMILES,IsomericSMILES,InChIKey/JSON"
    ),
    "cid": 5481173,
    "inchikey": "ORFOPKXBNMVMKC-DWVKKRMSSA-N",
    "molecular_formula": "C22H22N6O7S2",
    "fetched_on": "2026-10-15",
    "fetched_from": "m4air (m3 DNS cannot resolve pubchem.ncbi.nlm.nih.gov)",
    "why_not_ccd": (
        "free ceftazidime is absent from the PDB CCD (boltz mols library): RCSB "
        "full-text search over non-polymer entities only returns CAZ=ACYLATED "
        "CEFTAZIDIME (C17H19N5O7S2), RYE=hydrolyzed ceftazidime and fragments "
        "(CTJ, A1BIM, CB4); PubChem PUG xrefs list no PDB component for the free "
        "drug. The acylated CCD adduct is a covalent intermediate and was NOT "
        "used as a stand-in."
    ),
}

LIGAND_REGISTRY: dict[str, dict] = {
    "ceftazidime": {
        "mode": "smiles",
        "smiles": CEFTAZIDIME_SMILES,
        "source": "pubchem_pug",
        "provenance": CEFTAZIDIME_PROVENANCE,
    },
    "avibactam": {
        "mode": "ccd",
        "ccd": "FYG",
        "source": "boltz_ccd_library",
        "provenance": {
            "rcsb_name": "(2S,5R)-7-oxo-6-(sulfooxy)-1,6-diazabicyclo[3.2.1]octane-2-carboxamide",
            "formula": "C7H11N3O6S",
            "exact_mass": 265.0369,
            "pubchem_cid": 9835049,
            "pubchem_inchikey": "NDCUAPJVLWFHHB-UHNVWZDZSA-N",
            "verified": "formula + exact mass of ~/.boltz/mols/FYG.pkl match PubChem avibactam",
        },
    },
    "meropenem": {
        "mode": "ccd",
        "ccd": "MEM",
        "source": "boltz_ccd_library",
        "provenance": {
            "rcsb_name": (
                "(4R,5S,6S)-3-{[(3S,5S)-5-(dimethylcarbamoyl)pyrrolidin-3-yl]sulfanyl}-6-"
                "[(1R)-1-hydroxyethyl]-4-methyl-7-oxo-1-azabicyclo[3.2.0]hept-2-ene-2-carboxylic acid"
            ),
            "formula": "C17H25N3O5S",
            "exact_mass": 383.1515,
            "pubchem_cid": 441130,
            "pubchem_inchikey": "DMJNNHOOLUXYBV-PQTSNVLCSA-N",
            "verified": "formula + exact mass of ~/.boltz/mols/MEM.pkl match PubChem meropenem",
        },
    },
}

# Boltz-2 supports exactly ONE affinity ligand per record, so each ligand set
# names its affinity binder explicitly (co-ligands are still present in the
# complex and shape the pocket).
LIGAND_SETS: dict[str, dict] = {
    "caz_avi": {
        "ligands": ["ceftazidime", "avibactam"],
        "binder": "ceftazidime",
        "label": "ceftazidime + avibactam both present; affinity target = ceftazidime",
    },
    "mero": {
        "ligands": ["meropenem"],
        "binder": "meropenem",
        "label": "meropenem alone; affinity target = meropenem",
    },
}

PUBCHEM_CHECK_URL = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/ceftazidime/"
    "property/IsomericSMILES/JSON"
)

# MSA: m3 lost external DNS (api.colabfold.com / pubchem / pypi all unresolvable
# as of 2026-10-15), so `--use_msa_server` fails there. MSAs are fetched from the
# colabfold HTTP API on a machine with working DNS (m4air) via `fetch-msa`,
# transferred, and referenced as `msa:` files. The public server's ticket
# backends are not shared, so submit/status/download must ride ONE keep-alive
# connection (http.client), otherwise GETs hit a replica without the ticket.
COLABFOLD_HOST = "api.colabfold.com"
COLABFOLD_POLL_INTERVAL_S = 5
COLABFOLD_JOB_TIMEOUT_S = 900


class VariantError(RuntimeError):
    """Raised when a variants_json entry fails its WT-residue assertion."""


# --------------------------------------------------------------------------------------
# sequence construction
# --------------------------------------------------------------------------------------


def load_fasta(path: Path) -> dict[str, str]:
    """Parse a simple FASTA into {first_header_token: sequence}."""
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def apply_variants(ref: str, variants: list[dict], allele: str) -> str:
    """Apply variants_json (1-based sequential positions) onto the reference.

    Every substitution/deletion asserts the WT residue before applying, so a
    wrong reference or a wrong numbering convention aborts instead of silently
    producing a chimeric sequence. Insertions are anchored as "insert after
    reference position pos" (pos == 0 means before position 1), matching
    scripts/08_ambler_map.py.
    """
    subs: dict[int, tuple[str, str]] = {}
    dels: dict[int, str] = {}
    ins: list[tuple[int, str]] = []
    for v in variants:
        vtype = str(v.get("type"))
        pos = int(v["pos"])
        if vtype == "sub":
            subs[pos] = (str(v["ref_aa"]), str(v["mut_aa"]))
        elif vtype == "del":
            dels[pos] = str(v["ref_aa"])
        elif vtype == "ins":
            ins.append((pos, str(v["mut_aa"])))
        else:
            raise VariantError(f"{allele}: unsupported variant type {vtype!r}")

    for pos, (want, _mut) in sorted(subs.items()):
        if not 1 <= pos <= len(ref):
            raise VariantError(f"{allele}: sub position {pos} out of range (len {len(ref)})")
        got = ref[pos - 1]
        if got != want:
            raise VariantError(
                f"{allele}: WT assertion failed at position {pos}: "
                f"reference has {got!r}, variants_json expects {want!r}"
            )
    for pos, deleted in sorted(dels.items()):
        if not 1 <= pos <= pos + len(deleted) - 1 <= len(ref):
            raise VariantError(f"{allele}: del span {pos}+{deleted!r} out of range")
        got = ref[pos - 1 : pos - 1 + len(deleted)]
        if got != deleted:
            raise VariantError(
                f"{allele}: WT assertion failed for deletion at {pos}: "
                f"reference has {got!r}, variants_json expects {deleted!r}"
            )

    out: list[str] = []
    if any(pos == 0 for pos, _ in ins):
        out.extend(seq for pos, seq in sorted(ins) if pos == 0)
    i = 1
    while i <= len(ref):
        if i in dels:
            i += len(dels[i])
            continue
        out.append(subs[i][1] if i in subs else ref[i - 1])
        out.extend(seq for pos, seq in ins if pos == i)
        i += 1
    return "".join(out)


def carries_sequential_d179y(variants: list[dict]) -> bool:
    """True when variants contain the script-08 anchor sub D178Y (Ambler D179Y)."""
    pos, ref_aa, mut_aa = AMBLER_D179Y_SEQUENTIAL
    return any(
        v.get("type") == "sub" and int(v["pos"]) == pos and v.get("ref_aa") == ref_aa
        and v.get("mut_aa") == mut_aa
        for v in variants
    )


@dataclass
class CaseObject:
    allele: str
    sequence: str
    role: str  # wt_reference | exclusion_panel | added_d179y | comparator_non_d179y
    variants: list[dict]
    exclusion_reason: str
    notes: str
    fasta_match: bool
    seq_sha256: str = ""

    def __post_init__(self) -> None:
        if not self.seq_sha256:
            self.seq_sha256 = hashlib.sha256(self.sequence.encode("utf-8")).hexdigest()


def build_objects(
    exclusion_csv: Path = DEFAULT_EXCLUSION_CSV,
    labels_csv: Path = DEFAULT_LABELS_CSV,
    fasta_path: Path = DEFAULT_FASTA,
    include_kpc3_comparator: bool = True,
) -> tuple[list[CaseObject], dict]:
    """Build KPC-2 WT + all excluded KPC alleles (+ KPC-3 per the D179Y rule).

    Returns the objects and a build report carrying provenance for the KPC-3
    rule evaluation, FASTA cross-checks and the variants_json agreement check
    between the exclusion panel and bla_variant_labels.csv.
    """
    seqs = load_fasta(fasta_path)
    if WT_REFERENCE_ALLELE not in seqs:
        raise VariantError(f"{fasta_path}: missing reference allele {WT_REFERENCE_ALLELE}")
    ref = seqs[WT_REFERENCE_ALLELE]
    pos, ref_aa, _mut = AMBLER_D179Y_SEQUENTIAL
    if len(ref) < pos or ref[pos - 1] != ref_aa:
        raise VariantError(
            f"{WT_REFERENCE_ALLELE}: expected residue {ref_aa} at sequential position {pos}, "
            f"got {ref[pos - 1] if len(ref) >= pos else '<short seq>'!r}"
        )

    labels = {
        r["allele"]: r
        for r in read_csv_dicts(labels_csv)
        if r["gene_family"] == "KPC"
    }
    excluded = [
        r
        for r in read_csv_dicts(exclusion_csv)
        if r["gene_family"] == "KPC"
    ]
    excluded_alleles = sorted(r["allele"] for r in excluded)

    objects: list[CaseObject] = [
        CaseObject(
            allele=WT_REFERENCE_ALLELE,
            sequence=ref,
            role="wt_reference",
            variants=[],
            exclusion_reason="",
            notes="KPC-2 reference from allele_seqs.fa; variants relative to this allele",
            fasta_match=True,
        )
    ]

    report: dict = {
        "reference_allele": WT_REFERENCE_ALLELE,
        "reference_length": len(ref),
        "d179y_anchor": {
            "ambler": "D179Y",
            "sequential": f"{ref_aa}{pos}{AMBLER_D179Y_SEQUENTIAL[2]}",
            "source": "scripts/08_ambler_map.py",
        },
        "exclusion_panel_kpc_alleles": excluded_alleles,
        "variants_json_agreement_exclusion_vs_labels": {},
        "fasta_crosscheck": {},
        "kpc3_rule": {},
    }

    for row in excluded:
        allele = row["allele"]
        panel_variants = json.loads(row["variants_json"])
        if allele not in labels:
            raise VariantError(f"{allele}: in exclusion panel but missing from {labels_csv}")
        label_variants = json.loads(labels[allele]["variants_json"])
        agree = panel_variants == label_variants
        report["variants_json_agreement_exclusion_vs_labels"][allele] = agree
        if not agree:
            raise VariantError(
                f"{allele}: variants_json differs between exclusion panel and labels CSV"
            )
        seq = apply_variants(ref, label_variants, allele)
        fasta_seq = seqs.get(allele)
        fasta_match = fasta_seq == seq
        report["fasta_crosscheck"][allele] = fasta_match
        if not fasta_match:
            raise VariantError(
                f"{allele}: sequence built from variants_json does not match allele_seqs.fa"
            )
        objects.append(
            CaseObject(
                allele=allele,
                sequence=seq,
                role="exclusion_panel",
                variants=label_variants,
                exclusion_reason=row["exclusion_reason"],
                notes="Omega-loop exclusion panel (study_b_d179y_exclusion.csv)",
                fasta_match=fasta_match,
            )
        )

    # KPC-3 rule: add only when it is D179Y-type; it is NOT in the exclusion
    # panel. Data (labels + FASTA + AMRFinder clinical panel) show KPC-3 =
    # KPC-2 + H272Y, i.e. NOT D179Y-type, so it is recorded as an explicit
    # comparator (or dropped) rather than silently treated as a D179Y allele.
    if KPC3_RULE_ALLELE in labels and KPC3_RULE_ALLELE not in excluded_alleles:
        k3_variants = json.loads(labels[KPC3_RULE_ALLELE]["variants_json"])
        is_d179y = carries_sequential_d179y(k3_variants)
        if is_d179y:
            seq = apply_variants(ref, k3_variants, KPC3_RULE_ALLELE)
            objects.append(
                CaseObject(
                    allele=KPC3_RULE_ALLELE,
                    sequence=seq,
                    role="added_d179y",
                    variants=k3_variants,
                    exclusion_reason="",
                    notes="not in exclusion panel; added because variants_json carries sequential D178Y (Ambler D179Y)",
                    fasta_match=seqs.get(KPC3_RULE_ALLELE) == seq,
                )
            )
            report["kpc3_rule"] = {
                "is_d179y_type": True,
                "added": True,
                "role": "added_d179y",
            }
        elif include_kpc3_comparator:
            seq = apply_variants(ref, k3_variants, KPC3_RULE_ALLELE)
            objects.append(
                CaseObject(
                    allele=KPC3_RULE_ALLELE,
                    sequence=seq,
                    role="comparator_non_d179y",
                    variants=k3_variants,
                    exclusion_reason="",
                    notes=(
                        "NOT D179Y-type: variants_json is H272Y only (KPC-3 = KPC-2 + H272Y per "
                        "bla_variant_labels.csv / allele_seqs.fa / AMRFinder clinical panel); "
                        "included solely as an H272Y-only comparator for report parity"
                    ),
                    fasta_match=seqs.get(KPC3_RULE_ALLELE) == seq,
                )
            )
            report["kpc3_rule"] = {
                "is_d179y_type": False,
                "added": True,
                "role": "comparator_non_d179y",
                "variants": k3_variants,
            }
        else:
            report["kpc3_rule"] = {"is_d179y_type": False, "added": False}
    else:
        report["kpc3_rule"] = {"is_d179y_type": None, "added": False, "reason": "already in panel or absent from labels"}

    return objects, report


# --------------------------------------------------------------------------------------
# inputs (yaml) generation + ligand resolution
# --------------------------------------------------------------------------------------


def check_pubchem_ceftazidime(timeout: float = 15.0) -> dict:
    """Best-effort runtime check of the PubChem SMILES (records network status)."""
    try:
        with urlopen(PUBCHEM_CHECK_URL, timeout=timeout) as resp:  # noqa: S310
            payload = json.loads(resp.read().decode("utf-8"))
        smiles = payload["PropertyTable"]["Properties"][0]["SMILES"]
        return {"reachable": True, "smiles_matches_vendored": smiles == CEFTAZIDIME_SMILES}
    except (URLError, TimeoutError, KeyError, ValueError, OSError) as exc:
        return {"reachable": False, "error": f"{type(exc).__name__}: {exc}"}


def job_id(allele: str, set_name: str) -> str:
    return f"{allele}__{set_name}"


# --------------------------------------------------------------------------------------
# MSA fetch (colabfold HTTP API; run on a machine with working DNS)
# --------------------------------------------------------------------------------------


def merge_colabfold_a3m(uniref_text: str, env_text: str, query_seq: str) -> str:
    """Merge colabfold env-mode a3m files into one standard a3m.

    Query record first (as ``>query``), then non-query records from uniref and
    env files in order; duplicate sequences (incl. the repeated query in the
    env file) are dropped. Lowercase insertion characters are preserved.
    """

    def records(text: str) -> list[tuple[str, list[str]]]:
        recs: list[tuple[str, list[str]]] = []
        header: str | None = None
        lines: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                if header is not None:
                    recs.append((header, lines))
                header = line
                lines = []
            elif line.strip() and not line.startswith("#"):
                lines.append(line)
        if header is not None:
            recs.append((header, lines))
        return recs

    out_lines = [">query", query_seq]
    seen = {query_seq.replace("-", "").upper()}
    for text in (uniref_text, env_text):
        for header, seq_lines in records(text):
            key = "".join(seq_lines).replace("-", "").upper()
            if key in seen:
                continue
            seen.add(key)
            out_lines.append(header)
            out_lines.extend(seq_lines)
    return "\n".join(out_lines) + "\n"


def fetch_colabfold_msa(seq: str, timeout_s: float = COLABFOLD_JOB_TIMEOUT_S) -> tuple[str, dict]:
    """Fetch one env-mode MSA from the colabfold HTTP API.

    Submit/status/download ride a single keep-alive connection: the public
    server's ticket backends are not shared, so cross-connection GETs can hit a
    replica that answers ``400 invalid ID``.
    """
    ctx = ssl.create_default_context()
    conn = http.client.HTTPSConnection(COLABFOLD_HOST, 443, context=ctx, timeout=120)

    def req(method: str, path: str, body: bytes | None = None, headers: dict | None = None):
        conn.request(method, path, body=body, headers=headers or {})
        resp = conn.getresponse()
        return resp.status, resp.read()

    t0 = time.time()
    try:
        payload = urlencode({"q": f">101\n{seq}\n", "mode": "env"})
        status, data = req(
            "POST",
            "/ticket/msa",
            body=payload.encode(),
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "Content-Length": str(len(payload)),
                "User-Agent": "boltz",
            },
        )
        if status != 200:
            raise RuntimeError(f"colabfold submit failed: HTTP {status} {data[:120]!r}")
        ticket = json.loads(data.decode())
        jid, state = ticket["id"], ticket.get("status", "UNKNOWN")
        while state in ("PENDING", "RUNNING", "UNKNOWN"):
            if time.time() - t0 > timeout_s:
                raise TimeoutError(f"colabfold job {jid} timed out after {timeout_s}s")
            time.sleep(COLABFOLD_POLL_INTERVAL_S)
            status, data = req("GET", f"/ticket/{jid}", headers={"User-Agent": "boltz"})
            if status != 200:
                raise RuntimeError(f"colabfold status lost: HTTP {status} {data[:80]!r}")
            state = json.loads(data.decode()).get("status")
        if state != "COMPLETE":
            raise RuntimeError(f"colabfold job {jid} ended with status {state}")
        status, blob = req("GET", f"/result/download/{jid}", headers={"User-Agent": "boltz"})
        if status != 200:
            raise RuntimeError(f"colabfold download failed: HTTP {status} {blob[:80]!r}")
    finally:
        conn.close()
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:  # noqa: S314
        def read(name: str) -> str:
            handle = tar.extractfile(name)
            return handle.read().decode("utf-8") if handle else ""

        uniref = read("uniref.a3m")
        env = read("bfd.mgnify30.metaeuk30.smag30.a3m")
    text = merge_colabfold_a3m(uniref, env, seq)
    meta = {
        "ticket": jid,
        "elapsed_s": round(time.time() - t0, 1),
        "n_records": text.count(">"),
        "server": COLABFOLD_HOST,
        "mode": "env",
    }
    return text, meta


def cmd_fetch_msa(args: argparse.Namespace) -> int:
    objects, _ = build_objects(
        exclusion_csv=args.exclusion_csv,
        labels_csv=args.labels_csv,
        fasta_path=args.fasta,
        include_kpc3_comparator=not args.no_kpc3_comparator,
    )
    msa_dir: Path = args.msa_dir or (args.out / "msa")
    msa_dir.mkdir(parents=True, exist_ok=True)
    map_path = msa_dir / "map.json"
    mapping = json.loads(map_path.read_text(encoding="utf-8")) if map_path.exists() else {}
    seen: set[str] = set()
    rc = 0
    for obj in objects:
        key = obj.seq_sha256[:16]
        if key in seen:
            continue
        seen.add(key)
        a3m = msa_dir / f"{key}.a3m"
        if a3m.exists() and key in mapping:
            print(f"{obj.allele} ({key}): cached {mapping[key].get('n_records')} records")
            continue
        print(f"{obj.allele} ({key}): fetching from {COLABFOLD_HOST} ...", flush=True)
        try:
            text, meta = fetch_colabfold_msa(obj.sequence, timeout_s=args.msa_timeout)
        except Exception as exc:  # noqa: BLE001 - report and continue
            print(f"  FAILED: {type(exc).__name__}: {exc}", file=sys.stderr)
            rc = 1
            continue
        a3m.write_text(text, encoding="utf-8")
        mapping[key] = {"allele": obj.allele, "sha256": obj.seq_sha256, **meta}
        map_path.write_text(json.dumps(mapping, indent=2), encoding="utf-8")
        print(f"  ok: {meta['n_records']} records, {meta['elapsed_s']}s", flush=True)
    return rc


def render_input_yaml(sequence: str, ligands: list[str], binder: str, msa: str | None = None) -> str:
    """Render a boltz-2 input yaml (stdlib text; single quotes keep SMILES intact).

    ``msa`` is either the literal ``empty`` (single-sequence mode) or a path to
    an a3m file relative to the yaml's directory.
    """
    chains = ["B", "C", "D", "E"]
    if len(ligands) > len(chains):
        raise ValueError("too many ligands in one set")
    chain_of: dict[str, str] = {}
    lines = ["version: 1", "sequences:", "- protein:", "    id: A", f"    sequence: '{sequence}'"]
    if msa == "empty":
        lines.append("    msa: empty")
    elif msa:
        lines.append(f"    msa: '{msa}'")
    for ligand, chain in zip(ligands, chains):
        spec = LIGAND_REGISTRY[ligand]
        chain_of[ligand] = chain
        lines.append("- ligand:")
        lines.append(f"    id: {chain}")
        if spec["mode"] == "ccd":
            lines.append(f"    ccd: {spec['ccd']}")
        else:
            lines.append(f"    smiles: '{spec['smiles']}'")
    lines += ["properties:", "- affinity:", f"    binder: {chain_of[binder]}"]
    return "\n".join(lines) + "\n"


def build_inputs(
    objects: list[CaseObject],
    out_dir: Path,
    build_report: dict,
    pubchem_check: dict,
    msa_dir: Path | None = None,
) -> list[dict]:
    inputs_dir = out_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    jobs: list[dict] = []
    msa_sources: dict[str, str] = {}
    for obj in objects:
        msa_ref: str | None = None
        if msa_dir is not None:
            a3m = msa_dir / f"{obj.seq_sha256[:16]}.a3m"
            if a3m.exists():
                msa_ref = os.path.relpath(a3m, start=inputs_dir)
        if msa_ref is None:
            msa_ref = "empty"
        msa_sources[obj.allele] = msa_ref
        for set_name, lig_set in LIGAND_SETS.items():
            jid = job_id(obj.allele, set_name)
            path = inputs_dir / f"{jid}.yaml"
            path.write_text(
                render_input_yaml(
                    obj.sequence, lig_set["ligands"], lig_set["binder"], msa=msa_ref
                ),
                encoding="utf-8",
            )
            jobs.append(
                {
                    "job_id": jid,
                    "allele": obj.allele,
                    "ligand_set": set_name,
                    "ligands": lig_set["ligands"],
                    "binder": lig_set["binder"],
                    "yaml": str(path),
                    "role": obj.role,
                }
            )
    (inputs_dir / "index.json").write_text(json.dumps(jobs, indent=2), encoding="utf-8")
    meta = {
        "ood_note": OOD_NOTE,
        "ligand_sets": LIGAND_SETS,
        "ligand_registry": LIGAND_REGISTRY,
        "objects": [asdict(o) for o in objects],
        "build_report": build_report,
        "pubchem_runtime_check": pubchem_check,
        "msa": {
            "dir": str(msa_dir) if msa_dir else None,
            "per_allele": msa_sources,
            "note": (
                "colabfold API a3m files fetched off-m3 (m3 lost external DNS); "
                "'empty' = single-sequence mode"
            ),
        },
        "affinity_semantics": (
            "boltz-2 writes a single affinity_pred_value per invocation (the affinity head "
            "selects the best-ipTM structure sample); n structure samples drive ipTM median"
        ),
        "mps_patches": (
            "none required: the autocast-bf16 / linalg.det-fp32 / normalize_chain_ids patches in "
            "docs/setup_m3max.md target ESMFold2 (~/esm), while boltz-community 2.10.12 is an "
            "MPS-native branch whose own smoke ran clean"
        ),
    }
    (out_dir / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    sequences_fa = out_dir / "case_sequences.fa"
    with sequences_fa.open("w", encoding="utf-8") as fh:
        for obj in objects:
            fh.write(f">{obj.allele} role={obj.role} sha256={obj.seq_sha256}\n")
            seq = obj.sequence
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")
    return jobs


# --------------------------------------------------------------------------------------
# run
# --------------------------------------------------------------------------------------


def default_boltz_bin() -> str:
    env = os.environ.get("BOLTZ_BIN")
    if env:
        return env
    candidate = Path.home() / "miniforge3" / "envs" / "amr" / "bin" / "boltz"
    if candidate.exists():
        return str(candidate)
    return "boltz"


def predictions_dir(out_dir: Path, jid: str) -> Path:
    # boltz nests outputs under <out_dir>/boltz_results_<input_stem>/ when the
    # input is a single yaml file (boltz/main.py:1496)
    return out_dir / "runs" / jid / f"boltz_results_{jid}" / "predictions" / jid


def affinity_json_path(out_dir: Path, jid: str) -> Path:
    return predictions_dir(out_dir, jid) / f"affinity_{jid}.json"


def confidence_json_paths(out_dir: Path, jid: str) -> list[Path]:
    return sorted(predictions_dir(out_dir, jid).glob(f"confidence_{jid}_model_*.json"))


def job_is_complete(out_dir: Path, jid: str) -> bool:
    path = affinity_json_path(out_dir, jid)
    if not path.exists():
        return False
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return isinstance(data.get("affinity_pred_value"), (int, float))


def run_job(
    job: dict,
    out_dir: Path,
    boltz_bin: str,
    samples: int,
    seed: int,
    accelerator: str,
    log_path: Path,
    force: bool = False,
    use_msa_server: bool = False,
) -> dict:
    jid = job["job_id"]
    if not force and job_is_complete(out_dir, jid):
        return {"job_id": jid, "status": "skipped_done"}
    run_dir = out_dir / "runs" / jid
    run_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        boltz_bin,
        "predict",
        job["yaml"],
        "--accelerator",
        accelerator,
        "--out_dir",
        str(run_dir),
        "--seed",
        str(seed),
        "--diffusion_samples",
        str(samples),
        "--diffusion_samples_affinity",
        str(samples),
        "--output_format",
        "mmcif",
    ]
    if use_msa_server:
        cmd.append("--use_msa_server")
    if force:
        cmd.append("--override")
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)  # noqa: S603
    duration = time.time() - t0
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(f"\n===== {jid} ({time.strftime('%Y-%m-%d %H:%M:%S')}) =====\n")
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.write(proc.stdout[-8000:] + "\n")
        fh.write(proc.stderr[-4000:] + "\n")
        fh.write(f"returncode={proc.returncode} duration_s={duration:.1f}\n")
    ok = proc.returncode == 0 and job_is_complete(out_dir, jid)
    return {
        "job_id": jid,
        "status": "ok" if ok else "failed",
        "returncode": proc.returncode,
        "duration_s": round(duration, 1),
    }


def cmd_run(args: argparse.Namespace) -> int:
    out_dir: Path = args.out
    jobs_path = out_dir / "inputs" / "index.json"
    if not jobs_path.exists():
        print("inputs/index.json missing - run build first", file=sys.stderr)
        return 2
    jobs = json.loads(jobs_path.read_text(encoding="utf-8"))
    if args.limit:
        jobs = jobs[: args.limit]
    boltz_bin = args.boltz_bin or default_boltz_bin()
    log_path = args.log
    log_path.parent.mkdir(parents=True, exist_ok=True)
    status_path = out_dir / "runs_status.json"
    statuses = {}
    if status_path.exists() and not args.force:
        statuses = json.loads(status_path.read_text(encoding="utf-8"))
    print(f"running {len(jobs)} job(s); log: {log_path}")
    rc = 0
    for i, job in enumerate(jobs, 1):
        print(f"[{i}/{len(jobs)}] {job['job_id']} ...", flush=True)
        res = run_job(
            job,
            out_dir=out_dir,
            boltz_bin=boltz_bin,
            samples=args.samples,
            seed=args.seed,
            accelerator=args.accelerator,
            log_path=log_path,
            force=args.force,
            use_msa_server=args.use_msa_server,
        )
        print(f"[{i}/{len(jobs)}] {job['job_id']} -> {res['status']}", flush=True)
        statuses[job["job_id"]] = res
        status_path.write_text(json.dumps(statuses, indent=2), encoding="utf-8")
        if res["status"] == "failed":
            rc = 1
    return rc


# --------------------------------------------------------------------------------------
# aggregate
# --------------------------------------------------------------------------------------


def collect_job(out_dir: Path, jid: str, samples: int) -> dict:
    aff_path = affinity_json_path(out_dir, jid)
    if not aff_path.exists():
        return {"ok": False, "reason": "affinity json missing"}
    aff = json.loads(aff_path.read_text(encoding="utf-8"))
    confs = []
    for p in confidence_json_paths(out_dir, jid):
        confs.append(json.loads(p.read_text(encoding="utf-8")))
    iptms = [float(c["iptm"]) for c in confs if "iptm" in c]
    return {
        "ok": True,
        "affinity_pred_value": float(aff["affinity_pred_value"]),
        "affinity_probability_binary": aff.get("affinity_probability_binary"),
        "binder_chain": aff.get("binder_chain"),
        "iptms": iptms,
        "iptm_median": statistics.median(iptms) if iptms else None,
        "n_structure_samples": len(iptms),
        "n_samples_config": samples,
        "confidence_score_median": (
            statistics.median([float(c["confidence_score"]) for c in confs])
            if confs and "confidence_score" in confs[0]
            else None
        ),
    }


def write_summary(out_dir: Path, samples: int) -> dict:
    jobs = json.loads((out_dir / "inputs" / "index.json").read_text(encoding="utf-8"))
    collected: dict[str, dict] = {}
    failures: dict[str, str] = {}
    for job in jobs:
        res = collect_job(out_dir, job["job_id"], samples)
        if res["ok"]:
            collected[job["job_id"]] = res
        else:
            failures[job["job_id"]] = res["reason"]
    wt_affinity = {
        set_name: collected.get(job_id(WT_REFERENCE_ALLELE, set_name), {}).get("affinity_pred_value")
        for set_name in LIGAND_SETS
    }
    rows = []
    for job in jobs:
        jid = job["job_id"]
        res = collected.get(jid)
        if res is None:
            continue
        wt = wt_affinity.get(job["ligand_set"])
        delta = None if wt is None else res["affinity_pred_value"] - wt
        rows.append(
            {
                "allele": job["allele"],
                "ligand_set": job["ligand_set"],
                "affinity_median": round(res["affinity_pred_value"], 4),
                "affinity_wt_delta": "" if delta is None else round(delta, 4),
                "iptm_median": "" if res["iptm_median"] is None else round(res["iptm_median"], 4),
                "n_samples": res["n_structure_samples"],
                "ood_note": OOD_NOTE,
            }
        )
    summary_csv = out_dir / "summary.csv"
    with summary_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "allele",
                "ligand_set",
                "affinity_median",
                "affinity_wt_delta",
                "iptm_median",
                "n_samples",
                "ood_note",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)
    detail = out_dir / "summary_detail.csv"
    with detail.open("w", newline="", encoding="utf-8") as fh:
        fields = [
            "job_id",
            "allele",
            "role",
            "ligand_set",
            "binder",
            "affinity_pred_value",
            "affinity_probability_binary",
            "binder_chain",
            "iptm_median",
            "iptms",
            "confidence_score_median",
            "n_structure_samples",
        ]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for job in jobs:
            res = collected.get(job["job_id"])
            if res is None:
                continue
            writer.writerow(
                {
                    "job_id": job["job_id"],
                    "allele": job["allele"],
                    "role": job["role"],
                    "ligand_set": job["ligand_set"],
                    "binder": job["binder"],
                    "affinity_pred_value": round(res["affinity_pred_value"], 4),
                    "affinity_probability_binary": res["affinity_probability_binary"],
                    "binder_chain": res["binder_chain"],
                    "iptm_median": res["iptm_median"],
                    "iptms": ";".join(f"{v:.4f}" for v in res["iptms"]),
                    "confidence_score_median": res["confidence_score_median"],
                    "n_structure_samples": res["n_structure_samples"],
                }
            )
    struct_dir = out_dir / "structures"
    struct_dir.mkdir(parents=True, exist_ok=True)
    n_cif = 0
    for job in jobs:
        src_dir = predictions_dir(out_dir, job["job_id"])
        if not src_dir.is_dir():
            continue
        for cif in sorted(src_dir.glob(f"{job['job_id']}_model_*.cif")):
            target = struct_dir / cif.name
            target.write_bytes(cif.read_bytes())
            n_cif += 1
    report = {
        "n_jobs": len(jobs),
        "n_ok": len(collected),
        "failures": failures,
        "wt_affinity_by_set": wt_affinity,
        "n_structures_copied": n_cif,
        "summary_csv": str(summary_csv),
        "ood_note": OOD_NOTE,
    }
    (out_dir / "aggregate_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def cmd_aggregate(args: argparse.Namespace) -> int:
    report = write_summary(args.out, args.samples)
    print(json.dumps(report, indent=2))
    return 1 if report["failures"] else 0


# --------------------------------------------------------------------------------------
# cli
# --------------------------------------------------------------------------------------


def cmd_build(args: argparse.Namespace) -> int:
    objects, build_report = build_objects(
        exclusion_csv=args.exclusion_csv,
        labels_csv=args.labels_csv,
        fasta_path=args.fasta,
        include_kpc3_comparator=not args.no_kpc3_comparator,
    )
    pubchem_check = check_pubchem_ceftazidime()
    msa_dir: Path | None = args.msa_dir if getattr(args, "msa_dir", None) else (args.out / "msa")
    if msa_dir is not None and not msa_dir.is_dir():
        msa_dir = None
    jobs = build_inputs(objects, args.out, build_report, pubchem_check, msa_dir=msa_dir)
    print(f"built {len(objects)} object(s), {len(jobs)} job(s) -> {args.out}")
    for obj in objects:
        print(f"  {obj.allele:10s} {obj.role:22s} len={len(obj.sequence)} {obj.notes[:60]}")
    print("kpc3_rule:", json.dumps(build_report["kpc3_rule"]))
    print("pubchem_runtime_check:", json.dumps(pubchem_check))
    return 0


def cmd_all(args: argparse.Namespace) -> int:
    rc = cmd_build(args)
    if rc:
        return rc
    rc = cmd_run(args)
    agg = cmd_aggregate(args)
    return rc or agg


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    def common(p: argparse.ArgumentParser) -> None:
        p.add_argument("--out", type=Path, default=DEFAULT_OUT)
        p.add_argument("--samples", type=int, default=3)
        p.add_argument("--seed", type=int, default=42)
        p.add_argument("--accelerator", default="mps")
        p.add_argument("--boltz-bin", default=None)
        p.add_argument("--log", type=Path, default=DEFAULT_LOG)
        p.add_argument("--limit", type=int, default=0, help="run only the first N jobs")
        p.add_argument("--force", action="store_true", help="re-run completed jobs (--override)")
        p.add_argument("--exclusion-csv", type=Path, default=DEFAULT_EXCLUSION_CSV)
        p.add_argument("--labels-csv", type=Path, default=DEFAULT_LABELS_CSV)
        p.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
        p.add_argument(
            "--no-kpc3-comparator",
            action="store_true",
            help="do not add KPC-3 when it is not D179Y-type",
        )
        p.add_argument(
            "--msa-dir",
            type=Path,
            default=None,
            help="directory of <sha16>.a3m files (default: <out>/msa when present)",
        )
        p.add_argument(
            "--use-msa-server",
            action="store_true",
            help="let boltz call the colabfold MSA server (needs working DNS on the run host)",
        )

    p_build = sub.add_parser("build", help="build sequences + input yamls")
    common(p_build)
    p_run = sub.add_parser("run", help="run boltz predict for pending jobs")
    common(p_run)
    p_agg = sub.add_parser("aggregate", help="collect affinities/ipTM -> summary.csv")
    common(p_agg)
    p_all = sub.add_parser("all", help="build + run + aggregate")
    common(p_all)
    p_msa = sub.add_parser("fetch-msa", help="fetch colabfold MSAs for all case sequences")
    common(p_msa)
    p_msa.add_argument("--msa-timeout", type=float, default=COLABFOLD_JOB_TIMEOUT_S)

    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    if args.cmd == "build":
        return cmd_build(args)
    if args.cmd == "run":
        return cmd_run(args)
    if args.cmd == "aggregate":
        return cmd_aggregate(args)
    if args.cmd == "fetch-msa":
        return cmd_fetch_msa(args)
    return cmd_all(args)


if __name__ == "__main__":
    sys.exit(main())
