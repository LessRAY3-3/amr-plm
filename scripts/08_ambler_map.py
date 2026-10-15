#!/usr/bin/env python3
"""Map AMRFinder bla protein alleles to AA-variant labels vs family references.

v4-plan D5 unblocker. Reads data/processed/amrfinder_variants.csv, extracts
every unique bla protein allele (promoter/point-mutation symbols such as
blaTEMp_C32T / blaSHV_C-112A and digit-less generic symbols such as blaTEM are
excluded), fetches each allele's protein sequence from BLDB on demand
(http://bldb.eu/seq_prot/<class>-<enzyme>-prot.fasta; class A for TEM/SHV/
CTX-M/KPC, class D for OXA), diffs it against the family reference sequence,
and writes per-allele substitution labels to data/processed/bla_variant_labels.csv.

Family references: TEM-1, SHV-1, CTX-M-9, KPC-2, and the longest fetched OXA
sequence. BLDB requests are throttled (>=1.5 s) and resume-cached under
data/raw/bldb_cache_fasta/ (FASTA files plus a .404 marker per miss), so an
interrupted run continues where it stopped.

Positions are *sequential*: 1-based coordinates on the full-length BLDB
reference precursor (verified == NCBI "KPC-2 precursor" numbering for KPC).
Ambler numbering is left empty (ambler_position=null in variants_json): BLDB's
alignment.php mapping service is online-only, and the cached M-BLDB mutation
pages list Ambler-numbered mutant names without a sequential->Ambler position
table. Stats record that ambler mapping is unavailable offline.

KPC special check: KPC-2 residue 179 is T (sequential), so a literal "D179Y"
is impossible under sequential numbering; the literature/Hobson-Ambler
Omega-loop D179Y corresponds to sequential D178Y. The script reports which
mapped KPC alleles carry D178Y and the hit rate against
data/processed/clinical_variant_panel.csv (KPC-2-precursor rows compared
positionally; Ambler-numbered rows confirmed via the clinical KPC protein
FASTA where available).

Usage:
    .venv/bin/python scripts/08_ambler_map.py                 # full run
    .venv/bin/python scripts/08_ambler_map.py --delay 2.0     # slower throttle
    .venv/bin/python scripts/08_ambler_map.py --offline       # resume cache only
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import time
from collections import Counter
from pathlib import Path

import requests
from Bio import Align

REPO_ROOT = Path(__file__).resolve().parent.parent
VARIANTS_DEFAULT = REPO_ROOT / "data" / "processed" / "amrfinder_variants.csv"
CACHE_DIR_DEFAULT = REPO_ROOT / "data" / "raw" / "bldb_cache_fasta"
OUT_CSV_DEFAULT = REPO_ROOT / "data" / "processed" / "bla_variant_labels.csv"
OUT_STATS_DEFAULT = REPO_ROOT / "data" / "processed" / "bla_variant_labels.map_stats.json"
PANEL_DEFAULT = REPO_ROOT / "data" / "processed" / "clinical_variant_panel.csv"
KPC_FASTA_DEFAULT = REPO_ROOT / "data" / "raw" / "clinical" / "kpc_alleles_proteins.fasta"

BASE_URL = "http://bldb.eu"
DELAY_DEFAULT = 1.5  # seconds between BLDB requests (politeness throttle)
USER_AGENT = "AMR-pLM-ambler-map/1.0 (academic research; beta-lactamase labels)"

# Families this pass maps (sequence + reference available). Everything else
# from the variants table is counted unmapped with reason family_out_of_scope.
REFERENCE_ALLELES: dict[str, str | None] = {
    "TEM": "TEM-1",
    "SHV": "SHV-1",
    "CTX-M": "CTX-M-9",
    "KPC": "KPC-2",
    "OXA": None,  # resolved to the longest fetched OXA sequence
}
FAMILY_CLASS_PREFIX = {"TEM": "A", "SHV": "A", "CTX-M": "A", "KPC": "A", "OXA": "D"}

AMBLER_NOTE = (
    "ambler_position left empty: sequential->Ambler mapping needs BLDB "
    "alignment.php (online-only) or an authoritative alignment table; cached "
    "M-BLDB pages carry Ambler-numbered mutant names but no position map."
)

CSV_FIELDS = [
    "allele",
    "gene_family",
    "reference_allele",
    "variant_string",
    "n_variants",
    "variants_json",
    "seq_length",
    "source",
]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--variants", type=Path, default=VARIANTS_DEFAULT,
                        help="AMRFinder variants CSV (default: %(default)s)")
    parser.add_argument("--cache-dir", type=Path, default=CACHE_DIR_DEFAULT,
                        help="resume cache for BLDB FASTAs (default: %(default)s)")
    parser.add_argument("--out-csv", type=Path, default=OUT_CSV_DEFAULT,
                        help="output labels CSV (default: %(default)s)")
    parser.add_argument("--out-stats", type=Path, default=OUT_STATS_DEFAULT,
                        help="output stats JSON (default: %(default)s)")
    parser.add_argument("--panel", type=Path, default=PANEL_DEFAULT,
                        help="clinical variant panel for the KPC check")
    parser.add_argument("--kpc-fasta", type=Path, default=KPC_FASTA_DEFAULT,
                        help="clinical KPC protein FASTA for sequence confirmation")
    parser.add_argument("--delay", type=float, default=DELAY_DEFAULT,
                        help="seconds between BLDB requests (default: %(default)s)")
    parser.add_argument("--offline", action="store_true",
                        help="use only the resume cache; never hit the network")
    return parser.parse_args(argv)


# --------------------------------------------------------------------------- #
# allele extraction
# --------------------------------------------------------------------------- #

def family_of(allele: str) -> str:
    """'CTX-M-15' -> 'CTX-M'; 'OXY-2-11' -> 'OXY'; 'TEM-1B' -> 'TEM'."""
    name = allele
    while True:
        match = re.match(r"^(.*)-\d+[A-Za-z]?$", name)
        if not match:
            return name
        name = match.group(1)


def extract_bla_alleles(variants_csv: Path) -> tuple[list[str], dict]:
    """Unique bla protein allele names (without the 'bla' prefix) + exclusion stats."""
    symbols: set[str] = set()
    with variants_csv.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            symbol = row.get("gene_symbol", "")
            if symbol.startswith("bla"):
                symbols.add(symbol)

    alleles: list[str] = []
    excluded_no_digit: list[str] = []
    excluded_promoter_point: list[str] = []
    for symbol in sorted(symbols):
        if "_" in symbol:  # blaTEMp_C32T promoter / blaSHV_C-112A point syntax
            excluded_promoter_point.append(symbol)
        elif not re.search(r"\d", symbol):  # generic tokens: bla, blaTEM, blaZ...
            excluded_no_digit.append(symbol)
        else:
            alleles.append(symbol[3:])  # strip 'bla'

    stats = {
        "unique_bla_symbols": len(symbols),
        "excluded_promoter_or_point": excluded_promoter_point,
        "excluded_non_allele_no_digit": excluded_no_digit,
        "protein_alleles_considered": len(alleles),
    }
    return alleles, stats


# --------------------------------------------------------------------------- #
# BLDB sequence store (throttled fetch + resume cache)
# --------------------------------------------------------------------------- #

class FastaStore:
    """Resume-cached, politeness-throttled BLDB seq_prot FASTA store.

    Cache layout under cache_dir: ``<name>-prot.fasta`` on success,
    ``<name>-prot.fasta.404`` on HTTP 404 (so resumes skip known misses).
    ``fetcher=None`` disables the network (cache-only mode, used by tests).
    """

    def __init__(self, cache_dir: Path, delay: float = DELAY_DEFAULT,
                 fetcher=None, base_url: str = BASE_URL):
        self.cache_dir = cache_dir
        self.delay = delay
        self.fetcher = fetcher
        self.base_url = base_url
        self.n_cache_hits = 0
        self.n_fetched = 0
        self.n_404 = 0
        self.n_errors = 0
        self._last_request_at = 0.0
        cache_dir.mkdir(parents=True, exist_ok=True)

    def _throttle(self) -> None:
        wait = self._last_request_at + self.delay - time.monotonic()
        if wait > 0:
            time.sleep(wait)

    def _get_url(self, url: str) -> str | None:
        """HTTP GET with throttle; None on 404, raise on persistent error."""
        last_exc: Exception | None = None
        for attempt in range(3):
            self._throttle()
            self._last_request_at = time.monotonic()
            try:
                resp = requests.get(
                    url,
                    timeout=30,
                    headers={"User-Agent": USER_AGENT},
                )
            except requests.RequestException as exc:  # network layer
                last_exc = exc
                time.sleep(3 * (attempt + 1))
                continue
            if resp.status_code == 404:
                return None
            if resp.status_code >= 500:
                last_exc = RuntimeError(f"HTTP {resp.status_code}")
                time.sleep(3 * (attempt + 1))
                continue
            resp.raise_for_status()
            return resp.text
        raise RuntimeError(f"GET {url} failed after retries: {last_exc}")

    def get(self, enzyme_name: str) -> str | None:
        """Protein sequence for enzyme_name ('A-TEM-1'); None if 404/absent."""
        fasta_path = self.cache_dir / f"{enzyme_name}-prot.fasta"
        miss_path = self.cache_dir / f"{enzyme_name}-prot.fasta.404"
        if fasta_path.exists():
            self.n_cache_hits += 1
            return _parse_single_fasta(fasta_path.read_text(encoding="utf-8"))
        if miss_path.exists():
            self.n_cache_hits += 1
            return None
        if self.fetcher is None:
            return None
        try:
            text = self._get_url(f"{self.base_url}/seq_prot/{enzyme_name}-prot.fasta")
        except (RuntimeError, requests.RequestException) as exc:
            self.n_errors += 1
            print(f"[warn] {enzyme_name}: {exc}", flush=True)
            return None
        if text is None:
            self.n_404 += 1
            miss_path.touch()
            return None
        if not text.lstrip().startswith(">"):
            # PHP error page with HTTP 200: treat like a miss and remember it
            self.n_errors += 1
            print(f"[warn] {enzyme_name}: response is not FASTA", flush=True)
            miss_path.touch()
            return None
        fasta_path.write_text(text, encoding="utf-8")
        self.n_fetched += 1
        return _parse_single_fasta(text)

    def get_html(self, page: str) -> str:
        """Cached copy of a BLDB HTML page such as 'BLDB.php?prot=D'."""
        cache_path = self.cache_dir / (page.replace("?", "__") + ".html")
        if cache_path.exists():
            self.n_cache_hits += 1
            return cache_path.read_text(encoding="utf-8")
        if self.fetcher is None:
            raise RuntimeError(f"offline: missing cached page {cache_path}")
        text = self._get_url(f"{self.base_url}/{page}")
        if text is None:
            raise RuntimeError(f"GET {self.base_url}/{page} -> 404")
        cache_path.write_text(text, encoding="utf-8")
        self.n_fetched += 1
        return text


def _parse_single_fasta(text: str) -> str:
    seq = "".join(line.strip() for line in text.splitlines() if not line.startswith(">"))
    if not seq:
        raise ValueError("empty FASTA")
    return seq


def class_index(store: FastaStore, class_prefix: str) -> dict[str, str]:
    """Enzyme-name -> seq_prot href from a BLDB class page; lowercase-aware."""
    try:
        html = store.get_html(f"BLDB.php?prot={class_prefix}")
    except (RuntimeError, requests.RequestException) as exc:
        print(f"[warn] class page {class_prefix}: {exc}; falling back to constructed names",
              flush=True)
        return {}
    hrefs = set(re.findall(r'href=[\'"]seq_prot/([^\'"]+)-prot\.fasta[\'"]', html))
    index: dict[str, str] = {}
    for href in hrefs:
        if href.startswith(f"{class_prefix}-"):
            index[href] = href
    return index


def resolve_enzyme_name(allele: str, family: str, index: dict[str, str]) -> str | None:
    """'TEM-1' -> 'A-TEM-1', falling back to the class-page index (SHV-2A -> A-SHV-2a)."""
    expected = f"{FAMILY_CLASS_PREFIX[family]}-{allele}"
    if not index or expected in index:
        return expected
    lowered = {name.lower(): name for name in index}
    return lowered.get(expected.lower())


# --------------------------------------------------------------------------- #
# alignment + variant calls
# --------------------------------------------------------------------------- #

def _make_aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    return aligner


_ALIGNER = _make_aligner()


def diff_sequences(ref: str, alt: str) -> list[dict]:
    """Sequential-position diffs of alt vs ref (Biopython global alignment)."""
    if ref == alt:
        return []
    alignment = _ALIGNER.align(ref, alt)[0]
    ref_blocks, alt_blocks = alignment.aligned
    variants: list[dict] = []
    ref_end = alt_end = 0
    for (r_start, r_stop), (a_start, a_stop) in zip(ref_blocks, alt_blocks):
        r_start, r_stop, a_start, a_stop = int(r_start), int(r_stop), int(a_start), int(a_stop)
        if a_start > alt_end:  # residues present only in alt -> insertion
            variants.append(_ins(ref_end, alt[alt_end:a_start]))
        if r_start > ref_end:  # residues present only in ref -> deletion
            variants.append(_del(ref_end + 1, ref[ref_end:r_start]))
        for k in range(r_stop - r_start):
            if ref[r_start + k] != alt[a_start + k]:
                variants.append(_sub(r_start + k + 1, ref[r_start + k], alt[a_start + k]))
        ref_end, alt_end = r_stop, a_stop
    if ref_end < len(ref):
        variants.append(_del(ref_end + 1, ref[ref_end:]))
    if alt_end < len(alt):
        variants.append(_ins(ref_end, alt[alt_end:]))
    variants.sort(key=lambda v: (v["pos"], v["type"]))
    return variants


def _sub(pos: int, ref_aa: str, mut_aa: str) -> dict:
    return {"type": "sub", "pos": pos, "ref_aa": ref_aa, "mut_aa": mut_aa,
            "ambler_position": None}


def _del(pos: int, ref_aa: str) -> dict:
    return {"type": "del", "pos": pos, "ref_aa": ref_aa, "mut_aa": "",
            "ambler_position": None}


def _ins(pos: int, mut_aa: str) -> dict:
    # pos = number of reference residues before the insertion (1-based 'after')
    return {"type": "ins", "pos": pos, "ref_aa": "", "mut_aa": mut_aa,
            "ambler_position": None}


def format_variant(v: dict) -> str:
    if v["type"] == "sub":
        return f"{v['ref_aa']}{v['pos']}{v['mut_aa']}"
    if v["type"] == "del":
        return f"del_{v['ref_aa']}@{v['pos']}"
    anchor = f"after{v['pos']}" if v["pos"] > 0 else "before1"
    return f"ins{v['mut_aa']}@{anchor}"


def variant_string(variants: list[dict]) -> str:
    return ";".join(format_variant(v) for v in variants)


# --------------------------------------------------------------------------- #
# reference resolution + label building
# --------------------------------------------------------------------------- #

def resolve_references(store: FastaStore, index_by_class: dict[str, dict[str, str]]) -> dict[str, dict]:
    """Fetch reference sequences; OXA reference = longest fetched OXA sequence."""
    refs: dict[str, dict] = {}
    for family, allele in REFERENCE_ALLELES.items():
        if family == "OXA":
            continue
        name = resolve_enzyme_name(allele, family, index_by_class.get("A", {}))
        seq = store.get(name)
        if seq is None:
            print(f"[warn] reference {family}/{allele}: sequence not found ({name})", flush=True)
            continue
        refs[family] = {"reference_allele": allele, "reference_seq": seq,
                        "reference_source": "bldb_seq_prot"}
    # OXA: sweep every D-OXA-* enzyme on the class D page, keep the longest.
    index_d = index_by_class.get("D", {})
    oxa_names = sorted(n for n in index_d if re.fullmatch(r"D-OXA-\d+[A-Za-z]?", n))
    best_name, best_seq = None, None
    for i, name in enumerate(oxa_names, 1):
        seq = store.get(name)
        if seq is not None and (best_seq is None or len(seq) > len(best_seq)):
            best_name, best_seq = name, seq
        if i % 50 == 0:
            print(f"[OXA sweep] {i}/{len(oxa_names)} fetched", flush=True)
    if best_seq is not None:
        refs["OXA"] = {
            "reference_allele": best_name[len("D-"):],
            "reference_seq": best_seq,
            "reference_source": "bldb_seq_prot_longest_of_sweep",
        }
    else:
        print("[warn] OXA reference: no D-OXA-* sequence could be fetched", flush=True)
    return refs


def build_labels(
    alleles: list[str],
    store: FastaStore,
    refs: dict[str, dict],
    index_by_class: dict[str, dict[str, str]],
) -> tuple[list[dict], dict]:
    rows: list[dict] = []
    unmapped: dict[str, list[str]] = {
        "family_out_of_scope": [],
        "reference_unavailable": [],
        "sequence_not_found": [],
    }
    n_variants_hist: Counter[int] = Counter()
    for i, allele in enumerate(alleles, 1):
        family = family_of(allele)
        if family not in REFERENCE_ALLELES:
            unmapped["family_out_of_scope"].append(allele)
            continue
        if family not in refs:
            unmapped["reference_unavailable"].append(allele)
            continue
        name = resolve_enzyme_name(allele, family, index_by_class.get(FAMILY_CLASS_PREFIX[family], {}))
        seq = store.get(name) if name else None
        if seq is None:
            unmapped["sequence_not_found"].append(allele)
            continue
        ref = refs[family]
        variants = diff_sequences(ref["reference_seq"], seq)
        n_variants_hist[len(variants)] += 1
        rows.append({
            "allele": allele,
            "gene_family": family,
            "reference_allele": ref["reference_allele"],
            "variant_string": variant_string(variants),
            "n_variants": len(variants),
            "variants_json": json.dumps(variants, separators=(",", ":")),
            "seq_length": len(seq),
            "source": "bldb_seq_prot",
        })
        if i % 50 == 0:
            print(f"[labels] {i}/{len(alleles)} alleles processed", flush=True)
    label_stats = {
        "mapped": len(rows),
        "unmapped_total": sum(len(v) for v in unmapped.values()),
        "unmapped_by_reason": {k: len(v) for k, v in unmapped.items()},
        "unmapped_alleles": unmapped,
        "n_variants_distribution": {str(k): v for k, v in sorted(n_variants_hist.items())},
    }
    return rows, label_stats


# --------------------------------------------------------------------------- #
# KPC D179Y special check
# --------------------------------------------------------------------------- #

def _parse_fasta_records(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def verify_kpc_d179y(
    label_rows: list[dict],
    panel_path: Path,
    kpc_fasta_path: Path,
    kpc_ref_seq: str | None,
) -> dict:
    result: dict = {"reference": "KPC-2", "status": "ok"}
    if kpc_ref_seq is None:
        result["status"] = "skipped_no_reference"
        return result
    result["sequential_ref_aa_pos178"] = kpc_ref_seq[177] if len(kpc_ref_seq) >= 178 else None
    result["sequential_ref_aa_pos179"] = kpc_ref_seq[178] if len(kpc_ref_seq) >= 179 else None
    result["literal_D179Y_possible_under_sequential"] = (
        result["sequential_ref_aa_pos179"] == "D"
    )
    result["note"] = (
        "BLDB KPC-2 is the 293-aa precursor; sequential position 179 is T, so "
        "the literature Omega-loop D179Y (Hobson 'Ambler') maps to sequential "
        "D178Y. Positions here are sequential/precursor, not Ambler."
    )

    kpc_rows = [r for r in label_rows if r["gene_family"] == "KPC"]
    result["mapped_kpc_alleles"] = sorted(r["allele"] for r in kpc_rows)

    subs_by_allele: dict[str, set[tuple[str, int, str]]] = {}
    alleles_with_d178y: list[str] = []
    for row in kpc_rows:
        variants = json.loads(row["variants_json"])
        subs = {(v["ref_aa"], v["pos"], v["mut_aa"]) for v in variants if v["type"] == "sub"}
        subs_by_allele[row["allele"]] = subs
        if ("D", 178, "Y") in subs:
            alleles_with_d178y.append(row["allele"])
    result["alleles_with_sequential_D178Y"] = sorted(alleles_with_d178y)

    # ---- panel comparison -------------------------------------------------
    if not panel_path.exists():
        result["panel"] = {"status": "skipped_missing_panel"}
        return result
    panel_subs: dict[str, list[dict]] = {}
    with panel_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["gene"] != "KPC" or row["variant_type"] != "sub" or not row["position"]:
                continue
            panel_subs.setdefault(row["enzyme_variant"], []).append({
                "wt": row["wt_aa"], "pos": int(row["position"]), "mut": row["mut_aa"],
                "numbering": row["numbering"],
            })

    comparable = matched = 0
    missed_examples: list[dict] = []
    by_numbering: dict[str, dict[str, int]] = {}
    for allele, entries in sorted(panel_subs.items()):
        if allele not in subs_by_allele:
            continue
        for entry in entries:
            if entry["numbering"] != "KPC-2 precursor":
                bucket = by_numbering.setdefault(entry["numbering"], {"comparable": 0, "matched": 0})
                bucket["comparable"] += 1
                # Ambler positions are not sequential; match only via D179Y equivalence below
                continue
            comparable += 1
            by_numbering.setdefault("KPC-2 precursor", {"comparable": 0, "matched": 0})
            by_numbering["KPC-2 precursor"]["comparable"] += 1
            hit = (entry["wt"], entry["pos"], entry["mut"]) in subs_by_allele[allele]
            if hit:
                matched += 1
                by_numbering["KPC-2 precursor"]["matched"] += 1
            elif len(missed_examples) < 20:
                missed_examples.append({"allele": allele, **entry})
    result["panel"] = {
        "status": "ok",
        "kpc_alleles_in_panel": len(panel_subs),
        "kpc_alleles_mapped_and_in_panel": len(
            sorted(set(panel_subs) & set(subs_by_allele))
        ),
        "comparable_precursor_sub_rows": comparable,
        "matched": matched,
        "missed": comparable - matched,
        "hit_rate": round(matched / comparable, 4) if comparable else None,
        "by_numbering": by_numbering,
        "missed_examples": missed_examples,
    }

    # ---- D179Y (Ambler) specific ------------------------------------------
    d179y_alleles = sorted(
        allele for allele, entries in panel_subs.items()
        if any(e["numbering"] == "Ambler" and (e["wt"], e["pos"], e["mut"]) == ("D", 179, "Y")
               for e in entries)
    )
    covered = [a for a in d179y_alleles if a in subs_by_allele]
    recovered = [a for a in covered if ("D", 178, "Y") in subs_by_allele[a]]
    d179y_check: dict = {
        "panel_ambler_D179Y_alleles": d179y_alleles,
        "covered_by_amrfinder_mapped_alleles": covered,
        "recovered_as_sequential_D178Y": recovered,
    }

    # sequence-level confirmation via the clinical KPC protein FASTA
    confirmed: dict[str, list] = {}
    if kpc_fasta_path.exists():
        seqs: dict[str, str] = {}
        for header, seq in _parse_fasta_records(kpc_fasta_path.read_text(encoding="utf-8")):
            match = re.search(r"\b(KPC-\d+)\b", header)
            if match and match.group(1) not in seqs:
                seqs[match.group(1)] = seq
        clinical_kpc2 = seqs.get("KPC-2")
        result["bldb_KPC2_equals_clinical_KPC2"] = (
            clinical_kpc2 == kpc_ref_seq if clinical_kpc2 else None
        )
        for allele in d179y_alleles:
            seq = seqs.get(allele)
            if not seq:
                continue
            subs = diff_sequences(kpc_ref_seq, seq)
            confirmed[allele] = [
                format_variant(v) for v in subs
                if v["type"] == "sub" and v["pos"] in (178, 179)
            ]
    else:
        result["clinical_kpc_fasta"] = "missing"
    d179y_check["clinical_fasta_subs_at_178_179"] = confirmed
    result["d179y_check"] = d179y_check
    return result


# --------------------------------------------------------------------------- #
# pipeline
# --------------------------------------------------------------------------- #

def run_pipeline(args: argparse.Namespace) -> dict:
    alleles, universe_stats = extract_bla_alleles(args.variants)
    print(f"[alleles] {len(alleles)} bla protein alleles considered", flush=True)

    store = FastaStore(args.cache_dir, delay=0.0 if args.offline else args.delay,
                       fetcher=None if args.offline else requests)
    index_by_class = {
        prefix: class_index(store, prefix) for prefix in sorted(set(FAMILY_CLASS_PREFIX.values()))
    }
    refs = resolve_references(store, index_by_class)
    print(f"[refs] resolved families: {sorted(refs)}", flush=True)

    rows, label_stats = build_labels(alleles, store, refs, index_by_class)

    family_counts: dict[str, dict] = {}
    for family in sorted(set(family_of(a) for a in alleles)):
        fam_alleles = [a for a in alleles if family_of(a) == family]
        mapped = [r for r in rows if r["gene_family"] == family]
        family_counts[family] = {
            "n_alleles": len(fam_alleles),
            "mapped": len(mapped),
            "reference_allele": refs.get(family, {}).get("reference_allele"),
        }

    kpc_check = verify_kpc_d179y(
        rows, args.panel, args.kpc_fasta, refs.get("KPC", {}).get("reference_seq")
    )

    stats = {
        "generated_by": "scripts/08_ambler_map.py",
        "inputs": {
            "variants": str(args.variants),
            "cache_dir": str(args.cache_dir),
            "panel": str(args.panel),
            "kpc_fasta": str(args.kpc_fasta),
        },
        "mode": "offline_cache_only" if args.offline else "fetch_with_resume_cache",
        "allele_universe": universe_stats,
        "fetch": {
            "n_http_requests_fetched": store.n_fetched,
            "n_cache_hits": store.n_cache_hits,
            "n_404": store.n_404,
            "n_errors": store.n_errors,
            "delay_seconds": args.delay,
        },
        "references": {
            family: {k: v for k, v in ref.items() if k != "reference_seq"}
            | {"reference_seq_length": len(ref["reference_seq"])}
            for family, ref in refs.items()
        },
        "mapped": label_stats["mapped"],
        "unmapped_total": label_stats["unmapped_total"],
        "unmapped_by_reason": label_stats["unmapped_by_reason"],
        "unmapped_alleles": label_stats["unmapped_alleles"],
        "n_variants_distribution": label_stats["n_variants_distribution"],
        "families": family_counts,
        "ambler_mapping": {
            "status": "unavailable_offline",
            "ambler_position_filled": 0,
            "coverage": 0.0,
            "note": AMBLER_NOTE,
        },
        "kpc_d179y_check": kpc_check,
    }

    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    args.out_stats.parent.mkdir(parents=True, exist_ok=True)
    args.out_stats.write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n",
                              encoding="utf-8")
    return stats


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    stats = run_pipeline(args)
    print(
        f"[done] mapped={stats['mapped']} unmapped={stats['unmapped_total']} "
        f"-> {args.out_csv}",
        flush=True,
    )
    panel = stats["kpc_d179y_check"].get("panel", {})
    d179y = stats["kpc_d179y_check"].get("d179y_check", {})
    print(
        f"[kpc] D178Y alleles: "
        f"{stats['kpc_d179y_check'].get('alleles_with_sequential_D178Y')} | "
        f"panel hit rate: {panel.get('matched')}/{panel.get('comparable_precursor_sub_rows')} "
        f"({panel.get('hit_rate')}) | D179Y recovered: "
        f"{len(d179y.get('recovered_as_sequential_D178Y', []))}/"
        f"{len(d179y.get('panel_ambler_D179Y_alleles', []))}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
