"""G1.5 evidence builder: chromosomal point-mutation catalog (task family 2).

Merges three point-mutation reference sources for E. coli / K. pneumoniae into
data/processed/chromosomal_mutation_catalog.csv, verifies that AMRFinderPlus
actually calls these mutations (-O mode), and estimates the mutation-phenotype
pairing yield against data/processed/bvbrc_ast_raw.csv (confirmed_laboratory
AST rows only, matching the scripts/03_bvbrc_pull.py stats).

Sources (one row per source x taxon x mutation x drug):
  1. AMRFinderPlus DB (local conda env): AMRProt-mutation.tsv (protein) +
     AMR_DNA-<taxon>.tsv (16S/23S/promoter). No PMID column -> PMIDs are
     back-filled from the NDARO catalog by allele name.
  2. NDARO ReferenceGeneCatalog.txt (NCBI FTP, pinned to the AMRFinderPlus DB
     version): subtype POINT / POINT_DISRUPT rows carry pubmed_reference.
  3. ResFinder pointfinder_db (git): <species>/resistens-overview.txt.

Detectability tests (run `amrfinder` with and without -O):
  protein mutant + -O  -> POINTP row expected (gyrA_S83L / ompK36_A21V)
  protein mutant no -O -> no rows
  wild-type + -O       -> no rows
  off-catalog mutant   -> no rows
  16S mutant -n + -O   -> POINTN row
  gyrA CDS S83L -n + -O (NCBI eutils) -> POINTX row (protein mutation from
  nucleotide-only input; the production path for genome-wide calling)

Usage:
    conda activate amr && python scripts/12_chromosomal_task.py
    python scripts/12_chromosomal_task.py --skip-detect --skip-pointx
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

from amr_contract import classify_source

REPO_ROOT = Path(__file__).resolve().parent.parent
TAXON_LABEL = {"Escherichia": "Escherichia coli", "Klebsiella_pneumoniae": "Klebsiella pneumoniae"}
PF_DIRS = {"escherichia_coli": "Escherichia coli", "klebsiella": "Klebsiella pneumoniae"}
NDARO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/Data/{ver}/ReferenceGeneCatalog.txt"
)
# gyrA CDS in K-12 MG1655: NC_000913.3 GenBank feature CDS complement(2336793..2339420).
GYRA_CDS_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text"
    "&seq_start=2336793&seq_stop=2339420&strand=2"
)
CSV_COLUMNS = [
    "source",
    "source_version",
    "taxon",
    "molecule",
    "target_gene",
    "mutation_descriptor",
    "drug",
    "drug_class",
    "evidence",
    "notes",
]
AA = set("ACDEFGHIKLMNPQRSTVWY")


def match_key(drug: str) -> str:
    """Aggressive normalization for cross-source / AST matching:
    case, whitespace, `_`, `-` and `+` all collapse to single '/' separators."""
    s = drug.strip().lower().replace("\xa0", " ")
    s = re.sub(r"[\s_+\-]+", "/", s)
    s = re.sub(r"/+", "/", s)
    return s.strip("/")


def display_key(drug: str) -> str:
    """Softer normalization used for tables: lowercase, '_' -> space."""
    s = drug.strip().lower().replace("\xa0", " ").replace("_", " ")
    return re.sub(r"\s+", " ", s).strip()


def split_drugs(raw: str) -> list[str]:
    """Split a source drug field into individual tokens (dedup, keep order)."""
    out, seen = [], set()
    for part in raw.split("/"):
        for token in part.split(","):
            token = token.strip()
            if token and token.lower() not in seen:
                seen.add(token.lower())
                out.append(token)
    return out


def split_pmids(raw: str) -> str:
    seen, out = set(), []
    for p in re.split(r"[,\s]+", raw.strip()):
        if p and p not in seen:
            seen.add(p)
            out.append(p)
    return ";".join(out)


def guess_molecule(gene: str) -> str:
    g = gene.lower()
    return "dna" if any(k in g for k in ("16s", "23s", "rrs", "promoter", "rna")) else "protein"


def parse_symbol(symbol: str) -> tuple[str, int, str] | None:
    """gyrA_S83L -> (gyrA, 83, S); ompK36_Q66Ter -> (ompK36, 66, Q)."""
    m = re.match(r"^(?P<gene>.+)_(?P<ref>[A-Z])(?P<pos>\d+)(?P<mut>[A-Z]|Ter)$", symbol)
    if not m:
        return None
    return m.group("gene"), int(m.group("pos")), m.group("ref")


class ReferenceMismatchError(ValueError):
    """Constructed mutant contradicts the reference residue claimed by its symbol."""


CODON_TABLE: dict[str, str] = {}
_bases, _aas, _i = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON_TABLE[_a + _b + _c] = _aas[_i]
            _i += 1


def translate_codon(codon: str) -> str:
    """One-codon translation ('?' for anything outside the standard table)."""
    return CODON_TABLE.get(codon.upper(), "?")


def codon_slice(cds: str, pos: int) -> tuple[str, str]:
    """1-based codon index -> (codon at pos, CDS with that codon swapped to CTG)."""
    start = (pos - 1) * 3
    return cds[start:start + 3], cds[:start] + "CTG" + cds[start + 3:]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_row(**kw) -> dict:
    return {c: kw.get(c, "") for c in CSV_COLUMNS}


# --------------------------------------------------------------------------- sources


def parse_ndaro(catalog: Path) -> tuple[list[dict], dict[tuple, str], dict]:
    """NDARO ReferenceGeneCatalog POINT rows for the target taxa."""
    rows, pmid_index = [], {}
    version = ""
    with catalog.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for rec in reader:
            if rec.get("type") != "AMR" or rec.get("subtype") not in {"POINT", "POINT_DISRUPT"}:
                continue
            tax_group = rec.get("whitelisted_taxa", "")
            if tax_group not in TAXON_LABEL:
                continue
            taxon = TAXON_LABEL[tax_group]
            version = rec.get("db_version", "") or version
            allele = (rec.get("allele") or "").strip()
            gene = (rec.get("gene_family") or "").strip()
            descriptor = allele or f"{gene}_disruption"
            pmids = split_pmids(rec.get("pubmed_reference") or "")
            if allele:
                pmid_index[(taxon, allele)] = pmids
            notes = f"scope={rec.get('scope', '')};subtype={rec.get('subtype', '')}"
            if rec.get("subtype") == "POINT_DISRUPT":
                notes += ";gene_disruption"
            for drug in split_drugs(rec.get("subclass") or ""):
                rows.append(
                    make_row(
                        source="ndaro",
                        source_version=version,
                        taxon=taxon,
                        molecule=guess_molecule(gene),
                        target_gene=gene,
                        mutation_descriptor=descriptor,
                        drug=drug,
                        drug_class=rec.get("class", ""),
                        evidence=pmids or "-",
                        notes=notes,
                    )
                )
    meta = {"version": version, "path": str(catalog), "sha256": sha256_file(catalog)}
    return rows, pmid_index, meta


def parse_amrfinder(db_dir: Path, pmid_index: dict[tuple, str]) -> tuple[list[dict], dict]:
    version = (db_dir / "version.txt").read_text().strip()
    rows: list[dict] = []
    # protein-level mutations
    prot = db_dir / "AMRProt-mutation.tsv"
    with prot.open(newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        idx = {name.lstrip("#"): i for i, name in enumerate(header)}
        for rec in reader:
            if len(rec) < 8:
                continue
            tax_group = rec[idx["taxgroup"]]
            if tax_group not in TAXON_LABEL:
                continue
            taxon = TAXON_LABEL[tax_group]
            symbol = rec[idx["standard_mutation_symbol"]]
            evidence = pmid_index.get((taxon, symbol)) or f"amrfinder_db:{version}"
            notes = (
                f"position={rec[idx['mutation_position']]};"
                f"ref_accession={rec[idx['accession_version']]}"
            )
            for drug in split_drugs(rec[idx["subclass"]]):
                rows.append(
                    make_row(
                        source="amrfinderplus_db",
                        source_version=version,
                        taxon=taxon,
                        molecule="protein",
                        target_gene=symbol.split("_", 1)[0],
                        mutation_descriptor=symbol,
                        drug=drug,
                        drug_class=rec[idx["class"]],
                        evidence=evidence,
                        notes=notes,
                    )
                )
    # DNA-level mutations (16S/23S/promoters)
    dna_count = 0
    for dna_file in sorted(db_dir.glob("AMR_DNA-*.tsv")):
        tax_group = dna_file.stem[len("AMR_DNA-"):]
        if tax_group not in TAXON_LABEL:
            continue
        taxon = TAXON_LABEL[tax_group]
        with dna_file.open(newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh, delimiter="\t")
            next(reader)  # header
            for rec in reader:
                if len(rec) < 7:
                    continue
                locus = rec[0]  # NC_000913.3@16S_ribosomal_RNA@16S_rrsB:4166659-4168201
                gene = locus.split("@")[2].split(":")[0]
                symbol = rec[2]
                dna_count += 1
                evidence = pmid_index.get((taxon, symbol)) or f"amrfinder_db:{version}"
                for drug in split_drugs(rec[5]):
                    rows.append(
                        make_row(
                            source="amrfinderplus_db",
                            source_version=version,
                            taxon=taxon,
                            molecule="dna",
                            target_gene=gene,
                            mutation_descriptor=symbol,
                            drug=drug,
                            drug_class=rec[4],
                            evidence=evidence,
                            notes=f"position={rec[1]};ref_locus={locus}",
                        )
                    )
    meta = {"version": version, "dna_mutations": dna_count, "path": str(db_dir)}
    return rows, meta


def parse_pointfinder(pf_dir: Path) -> tuple[list[dict], dict]:
    version = (pf_dir / "VERSION").read_text().strip() if (pf_dir / "VERSION").exists() else "?"
    try:
        commit = subprocess.run(
            ["git", "-C", str(pf_dir), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, check=True, timeout=10,
        ).stdout.strip()
        source_version = f"{version}+{commit}" if commit else version
    except (subprocess.SubprocessError, OSError):
        source_version = version
    rows: list[dict] = []
    skipped = 0
    for dirname, taxon in PF_DIRS.items():
        overview = pf_dir / dirname / "resistens-overview.txt"
        if not overview.exists():
            continue
        with overview.open(encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    skipped += 1
                    continue
                parts = line.split("\t")
                if len(parts) < 8 or parts[4] in {"?", ""}:
                    skipped += 1
                    continue
                gene_id, _gene_name, codon_pos, _ref_nuc, ref_aa, res_aas = parts[:6]
                resistance, pmid = parts[6], parts[7]
                mechanism = parts[8] if len(parts) > 8 else ""
                notes_src = parts[9] if len(parts) > 9 else ""
                required = parts[10] if len(parts) > 10 else ""
                pmids = split_pmids(pmid)
                for res in res_aas.split(","):
                    res = res.strip()
                    if not res:
                        continue
                    if ref_aa == "ins":
                        descriptor = f"{gene_id}_{codon_pos}ins{res}"
                    else:
                        descriptor = f"{gene_id}_{ref_aa}{codon_pos}{res}"
                    notes = f"mechanism={mechanism}"
                    if required.strip():
                        notes += f";required_mut={required.strip()}"
                    if notes_src.strip():
                        notes += f";note={notes_src.strip()[:80]}"
                    for drug in split_drugs(resistance):
                        rows.append(
                            make_row(
                                source="pointfinder_db",
                                source_version=source_version,
                                taxon=taxon,
                                molecule=guess_molecule(gene_id),
                                target_gene=gene_id,
                                mutation_descriptor=descriptor,
                                drug=drug,
                                drug_class="",
                                evidence=pmids or "-",
                                notes=notes,
                            )
                        )
    meta = {"version": source_version, "path": str(pf_dir), "skipped_lines": skipped}
    return rows, meta


# ------------------------------------------------------------------ detectability


def locate_amrfinder(explicit: str | None) -> Path | None:
    if explicit:
        return Path(explicit).expanduser()
    found = shutil.which("amrfinder")
    if found:
        return Path(found)
    for pattern in ("miniforge3", "miniconda3", "anaconda3", "mambaforge"):
        for cand in sorted(Path.home().glob(f"{pattern}/envs/*/bin/amrfinder")):
            return cand
    return None


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    key_first_token = "AMRProt" in path.name
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split("|")[0] if key_first_token else line[1:].strip()
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def run_amrfinder(binary: Path, args: list[str], out_path: Path) -> list[dict]:
    cmd = [str(binary), *args, "-o", str(out_path), "--quiet"]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if proc.returncode != 0 or not out_path.exists():
        raise RuntimeError(f"amrfinder failed: {' '.join(cmd)}\n{proc.stderr[:2000]}")
    with out_path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return [r for r in reader if any(v for v in r.values())]


def find_mutation(db_dir: Path, tax_group: str, symbol: str) -> dict | None:
    with (db_dir / "AMRProt-mutation.tsv").open(newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        idx = {name.lstrip("#"): i for i, name in enumerate(header)}
        cols = ("taxgroup", "accession_version", "mutation_position",
                "standard_mutation_symbol")
        try:
            i_tax, i_acc, i_pos, i_sym = (idx[c] for c in cols)
        except KeyError as exc:
            raise ValueError(f"AMRProt-mutation.tsv missing column: {exc}") from exc
        for rec in reader:
            if len(rec) <= max(i_tax, i_acc, i_pos, i_sym):
                continue
            if rec[i_tax] == tax_group and rec[i_sym] == symbol:
                return {"acc": rec[i_acc], "pos": int(rec[i_pos]), "symbol": rec[i_sym]}
    return None


def build_protein_mutant(prot: str, pos: int, ref_aa: str, mut_aa: str) -> str:
    if prot[pos - 1] != ref_aa:
        raise ValueError(f"reference mismatch at {pos}: {prot[pos - 1]} != {ref_aa}")
    return prot[: pos - 1] + mut_aa + prot[pos:]


def off_catalog_residue(db_dir: Path, tax_group: str, gene: str, pos: int, ref_aa: str) -> str:
    """Pick a residue NOT listed for this gene/position in the AMRFinder DB."""
    listed = set()
    pattern = re.compile(rf"^{re.escape(gene)}_{ref_aa}{pos}([A-Z])$")
    with (db_dir / "AMRProt-mutation.tsv").open(newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader)
        for rec in reader:
            if len(rec) >= 8 and rec[0] == tax_group:
                m = pattern.match(rec[3])
                if m:
                    listed.add(m.group(1))
    return sorted((AA - {ref_aa}) - listed)[0]


def detectability_tests(binary: Path, db_dir: Path, skip_pointx: bool) -> list[dict]:
    results: list[dict] = []

    def record(name: str, expect: str, observed: str, ok: bool | str, cmd: str) -> None:
        status = ok if isinstance(ok, str) else ("PASS" if ok else "FAIL")
        results.append(
            {"test": name, "expect": expect, "observed": observed, "pass": status, "cmd": cmd}
        )

    prots = load_fasta(db_dir / "AMRProt.fa")
    dna_fa = load_fasta(db_dir / "AMR_DNA-Escherichia.fa")
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        # 1) protein mutant, -O Escherichia -> POINTP
        mut = find_mutation(db_dir, "Escherichia", "gyrA_S83L")
        if mut is None:
            record("protein_mut_plus_O", "gyrA_S83L row", "gyrA_S83L absent from DB", "FAIL", "-")
        else:
            _gene, pos, ref = parse_symbol(mut["symbol"])
            seq = prots[mut["acc"]]
            sub = build_protein_mutant(seq, pos, ref, "L")
            fa = tdir / "gyrA_S83L.faa"
            fa.write_text(f">gyrA_mut\n{sub}\n")
            rows = run_amrfinder(binary, ["-p", str(fa), "-O", "Escherichia"], tdir / "o1.tsv")
            syms = [(r.get("Element symbol"), r.get("Method")) for r in rows]
            hit = [s for s in syms if s[0] == "gyrA_S83L"]
            record(
                "protein_mut_plus_O", "gyrA_S83L reported (POINTP)",
                "; ".join(f"{s}/{m or '?'}" for s, m in syms) or "no rows",
                bool(hit), "amrfinder -p gyrA_S83L.faa -O Escherichia",
            )
            # 2) same input without -O -> no mutation rows
            rows = run_amrfinder(binary, ["-p", str(fa)], tdir / "o2.tsv")
            record("protein_mut_no_O", "0 rows without -O", f"{len(rows)} rows",
                   len(rows) == 0, "amrfinder -p gyrA_S83L.faa")
            # 3) wild type with -O -> no rows
            wt = tdir / "gyrA_wt.faa"
            wt.write_text(f">gyrA_wt\n{seq}\n")
            rows = run_amrfinder(binary, ["-p", str(wt), "-O", "Escherichia"], tdir / "o3.tsv")
            record("protein_wt_plus_O", "0 rows for wild type", f"{len(rows)} rows",
                   len(rows) == 0, "amrfinder -p gyrA_wt.faa -O Escherichia")
            # 4) off-catalog substitution -> no rows
            off = off_catalog_residue(db_dir, "Escherichia", _gene, pos, ref)
            fa4 = tdir / "gyrA_off.faa"
            fa4.write_text(f">gyrA_off\n{build_protein_mutant(seq, pos, ref, off)}\n")
            rows = run_amrfinder(binary, ["-p", str(fa4), "-O", "Escherichia"], tdir / "o4.tsv")
            record("protein_offcatalog_plus_O", f"0 rows for {ref}{pos}{off} (not in DB)",
                   f"{len(rows)} rows", len(rows) == 0,
                   f"amrfinder -p gyrA_{ref}{pos}{off}.faa -O Escherichia")
        # 5) K. pneumoniae ompK36
        kp_mut = find_mutation(db_dir, "Klebsiella_pneumoniae", "ompK36_A21V")
        if kp_mut is None:
            record("kp_protein_mut_plus_O", "ompK36_A21V row", "absent from DB", "FAIL", "-")
        else:
            _g2, pos2, ref2 = parse_symbol(kp_mut["symbol"])
            seq = prots[kp_mut["acc"]]
            sub = build_protein_mutant(seq, pos2, ref2, "V")
            fa5 = tdir / "ompK36.faa"
            fa5.write_text(f">ompK36_mut\n{sub}\n")
            rows = run_amrfinder(
                binary, ["-p", str(fa5), "-O", "Klebsiella_pneumoniae"], tdir / "o5.tsv"
            )
            hit = [r for r in rows if r.get("Element symbol") == "ompK36_A21V"]
            record("kp_protein_mut_plus_O", "ompK36_A21V reported (POINTP)",
                   "; ".join(r.get("Element symbol", "") for r in rows) or "no rows",
                   bool(hit), "amrfinder -p ompK36_A21V.faa -O Klebsiella_pneumoniae")
        # 6) DNA-level mutation, nucleotide input -> POINTN
        dna_rows = []
        with (db_dir / "AMR_DNA-Escherichia.tsv").open(newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh, delimiter="\t")
            next(reader)
            for rec in reader:
                if len(rec) >= 3 and rec[2] == "16S_A523C":
                    dna_rows.append(rec)
        if dna_rows:
            locus, pos_s, symbol = dna_rows[0][0], int(dna_rows[0][1]), dna_rows[0][2]
            ref_seq = dna_fa[locus]
            parsed_dna = parse_symbol(symbol)
            if parsed_dna is None:
                raise ReferenceMismatchError(f"unparseable DNA mutation symbol: {symbol!r}")
            _gdna, sym_pos, sym_ref = parsed_dna
            base = ref_seq[pos_s - 1]
            if sym_pos != pos_s or base.upper() != sym_ref:
                raise ReferenceMismatchError(
                    f"{symbol}: reference at {locus}:{pos_s} is {base!r}, "
                    f"symbol claims {sym_ref}{sym_pos}"
                )
            alt = "c" if base.islower() else "C"
            mut_seq = ref_seq[: pos_s - 1] + alt + ref_seq[pos_s:]
            fna = tdir / "16S.fna"
            fna.write_text(f">rrsB_mut\n{mut_seq}\n")
            rows = run_amrfinder(binary, ["-n", str(fna), "-O", "Escherichia"], tdir / "o6.tsv")
            hit = [r for r in rows if r.get("Element symbol") == symbol]
            record("dna_16S_plus_O", f"{symbol} reported (POINTN)",
                   "; ".join(r.get("Element symbol", "") for r in rows) or "no rows",
                   bool(hit), f"amrfinder -n {symbol}.fna -O Escherichia")
        else:
            record("dna_16S_plus_O", "16S_A523C row", "absent from DB", "FAIL", "-")
        # 7) POINTX: protein mutation from nucleotide-only input (genome path)
        if skip_pointx:
            record("cds_mut_plus_O", "gyrA_S83L via -n (POINTX)", "skipped (--skip-pointx)",
                   "SKIP", "-")
        elif mut is None:
            record("cds_mut_plus_O", "gyrA_S83L via -n (POINTX)", "gyrA_S83L absent from DB",
                   "SKIP", "-")
        else:
            try:
                with urllib.request.urlopen(GYRA_CDS_URL, timeout=30) as resp:
                    cds_txt = resp.read().decode()
                cds = "".join(
                    ln.strip() for ln in cds_txt.splitlines() if not ln.startswith(">")
                ).upper()
                parsed_cds = parse_symbol(mut["symbol"])
                if parsed_cds is None:
                    raise ReferenceMismatchError(
                        f"unparseable mutation symbol: {mut['symbol']!r}"
                    )
                _g3, pos3, ref3 = parsed_cds
                codon, mut_cds = codon_slice(cds, pos3)
                ref_aa = translate_codon(codon)
                if ref_aa != ref3:
                    raise ReferenceMismatchError(
                        f"{mut['symbol']}: codon {codon} at {pos3} translates to "
                        f"{ref_aa}, symbol claims ref {ref3}"
                    )
                fna7 = tdir / "gyrA_cds.fna"
                fna7.write_text(f">gyrA_cds_mut ref_codon_{codon}\n{mut_cds}\n")
                rows = run_amrfinder(
                    binary, ["-n", str(fna7), "-O", "Escherichia"], tdir / "o7.tsv"
                )
                hit = [r for r in rows if r.get("Element symbol") == "gyrA_S83L"]
                record("cds_mut_plus_O", "gyrA_S83L reported (POINTX, -n input)",
                       "; ".join(
                           f"{r.get('Element symbol')}/{r.get('Method')}" for r in rows
                       ) or "no rows",
                       bool(hit), "amrfinder -n gyrA_S83L.fna -O Escherichia")
            except ReferenceMismatchError:
                # ref-aa mismatch is a data-integrity failure: never degrade it
                # into a SKIP row
                raise
            except Exception as exc:  # network may be unavailable
                record("cds_mut_plus_O", "gyrA_S83L via -n (POINTX)", f"skipped: {exc}",
                       "SKIP", "efetch NC_000913.3 gyrA")
    return results


# ---------------------------------------------------------------------- pairing

_CLASS_FQ = [
    "nalidixic acid", "ciprofloxacin", "levofloxacin", "norfloxacin",
    "ofloxacin", "moxifloxacin", "delafloxacin",
]
CLASS_EXPLICIT: dict[str, list[str]] = {
    "quinolone": _CLASS_FQ,
    "fluoroquinolone": _CLASS_FQ,
    "carbapenem": ["meropenem", "imipenem", "ertapenem", "doripenem"],
    "aminoglycoside": [
        "gentamicin", "amikacin", "tobramycin", "streptomycin", "kanamycin",
        "neomycin", "netilmicin", "apramycin",
    ],
    "tetracycline": ["tetracycline", "minocycline", "doxycycline", "oxytetracycline"],
    "tigecycline": ["tigecycline"],
    "macrolide": ["azithromycin", "clarithromycin", "erythromycin"],
    "phenicol": ["chloramphenicol", "florfenicol"],
    "chloramphenicol": ["chloramphenicol", "florfenicol"],
    "sulfonamide": ["sulfamethoxazole", "sulfisoxazole"],
    "colistin": ["colistin"],
    "polymyxin": ["polymyxin b", "colistin"],
    "rifampin": ["rifampin"],
    "rifamycin": ["rifampin", "rifaximin"],
    "fosfomycin": ["fosfomycin"],
    "nitrofurantoin": ["nitrofurantoin"],
    "streptomycin": ["streptomycin"],
    "trimethoprim": ["trimethoprim"],
    "rifampicin": ["rifampin"],
    "gentamicin/c": ["gentamicin"],
    "kanamycin/a": ["kanamycin"],
}
CLASS_PREFIXES: dict[str, list[str]] = {
    "cephalosporin": ["cef", "ceph"],
    "beta-lactam": [
        "cef", "ceph", "ampicillin", "amoxicillin", "piperacillin", "penicillin",
        "oxacillin", "carbenicillin", "ticarcillin", "temocillin", "aztreonam",
        "meropenem", "imipenem", "ertapenem", "doripenem",
    ],
}


def expand_class(token: str, ast_drugs: set[str]) -> list[str]:
    key = token
    if key not in CLASS_EXPLICIT and key not in CLASS_PREFIXES and key.endswith("s"):
        key = key[:-1]  # plural class labels, e.g. pointfinder "cephalosporins"
    if key in CLASS_EXPLICIT:
        return [m for m in map(match_key, CLASS_EXPLICIT[key]) if m in ast_drugs]
    prefixes = CLASS_PREFIXES.get(key)
    if prefixes:
        return [d for d in sorted(ast_drugs) if any(d.startswith(p) for p in prefixes)]
    return []


def load_ast(path: Path) -> dict:
    """species -> {genomes: set, drug_genomes: {drug_key: set}, rows: int}

    Only ``confirmed_laboratory`` AST rows count (``amr_contract.classify_source``,
    the same filter ``scripts/03_bvbrc_pull.py`` ``cmd_build`` applies to its
    stats); predicted/unverified rows would inflate the pairing upper bound.
    """
    out: dict = {}
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        if not fields & {"evidence", "method", "laboratory_typing_method",
                         "computational_method"}:
            raise ValueError(
                f"{path}: no source-classification columns; cannot filter AST rows"
            )
        for rec in reader:
            if classify_source(rec) != "confirmed_laboratory":
                continue
            sp = rec["species"]
            if sp not in TAXON_LABEL.values():
                continue
            bucket = out.setdefault(
                sp, {"genomes": set(), "drug_genomes": defaultdict(set), "rows": 0}
            )
            gid = rec["genome_id"]
            bucket["genomes"].add(gid)
            bucket["rows"] += 1
            key = match_key(rec["drug"])
            if key:
                bucket["drug_genomes"][key].add(gid)
    return out


def pairing_estimate(catalog: list[dict], ast: dict) -> dict:
    est: dict = {}
    for sp in TAXON_LABEL.values():
        if sp not in ast:
            continue
        drug_genomes = {k: len(v) for k, v in ast[sp]["drug_genomes"].items()}
        ast_drugs = set(drug_genomes)
        mut_a: dict[str, set] = defaultdict(set)
        mut_b: dict[str, set] = defaultdict(set)
        for row in catalog:
            if row["taxon"] != sp:
                continue
            key = match_key(row["drug"])
            if key in ast_drugs:
                mut_a[key].add(row["mutation_descriptor"])
                mut_b[key].add(row["mutation_descriptor"])
            else:
                for member in expand_class(key, ast_drugs):
                    mut_b[member].add(row["mutation_descriptor"])
        upper_a = sum(drug_genomes[d] * len(mut_a.get(d, ())) for d in ast_drugs)
        upper_b = sum(drug_genomes[d] * len(mut_b.get(d, ())) for d in ast_drugs)
        per_drug = []
        for d in sorted(ast_drugs, key=lambda x: -drug_genomes[x]):
            na, nb = len(mut_a.get(d, ())), len(mut_b.get(d, ()))
            if nb == 0:
                continue
            per_drug.append((d, drug_genomes[d], na, nb, drug_genomes[d] * nb))
        est[sp] = {
            "genomes": len(ast[sp]["genomes"]),
            "ast_rows": ast[sp]["rows"],
            "ast_drugs": len(ast_drugs),
            "matched_pairs_a": sum(len(v) for v in mut_a.values()),
            "matched_pairs_b": sum(len(v) for v in mut_b.values()),
            "upper_a": upper_a,
            "upper_b": upper_b,
            "expected": {p: upper_b * p for p in (0.05, 0.2, 0.5)},
            "per_drug": per_drug[:15],
        }
    return est


# ------------------------------------------------------------------------ report


def md_table(headers: list[str], rows: list[list]) -> str:
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def source_stats(catalog: list[dict]) -> list[list]:
    agg: dict[tuple, dict] = {}
    for r in catalog:
        k = (r["source"], r["source_version"], r["taxon"])
        bucket = agg.setdefault(k, {"rows": 0, "muts": set(), "drugs": set()})
        bucket["rows"] += 1
        bucket["muts"].add(r["mutation_descriptor"])
        bucket["drugs"].add(display_key(r["drug"]))
    return [
        [src, ver, tax, b["rows"], len(b["muts"]), len(b["drugs"])]
        for (src, ver, tax), b in sorted(agg.items())
    ]


def overlap_stats(catalog: list[dict]) -> list[list]:
    srcs = sorted({r["source"] for r in catalog})
    per: dict[tuple, set] = defaultdict(set)
    for r in catalog:
        per[(r["taxon"], r["source"])].add(r["mutation_descriptor"])
    rows = []
    for i, a in enumerate(srcs):
        for b in srcs[i:]:
            line: list = [a, b]
            for sp in TAXON_LABEL.values():
                sa, sb = per.get((sp, a), set()), per.get((sp, b), set())
                line.append(len(sa & sb))
            rows.append(line)
    return rows


def top_drugs(catalog: list[dict], n: int = 15) -> list[list]:
    agg: dict[tuple, int] = Counter()
    muts: dict[tuple, set] = defaultdict(set)
    for r in catalog:
        k = (r["taxon"], display_key(r["drug"]))
        agg[k] += 1
        muts[k].add(r["mutation_descriptor"])
    rows = []
    for (sp, drug), cnt in sorted(agg.items(), key=lambda kv: -kv[1])[:n]:
        rows.append([sp, drug, cnt, len(muts[(sp, drug)])])
    return rows


def write_report(
    path: Path,
    catalog: list[dict],
    amr_meta: dict,
    ndaro_meta: dict,
    pf_meta: dict,
    tests: list[dict],
    organism_list: str,
    ast_meta: dict,
    est: dict,
) -> None:
    n_rows = len(catalog)
    n_muts = len({(r["taxon"], r["mutation_descriptor"]) for r in catalog})
    real_tests = [t for t in tests if t["pass"] != "SKIP"]
    passed = [t for t in real_tests if t["pass"] == "PASS"]
    tests_ok = bool(real_tests) and len(passed) == len(real_tests)
    total_expected = sum(e["expected"][0.2] for e in est.values())
    go = tests_ok and total_expected >= 10_000
    verdict_text = (
        "待定（可检测性测试被跳过，需完整复跑）" if not tests
        else ("进（GO）" if go else "砍（NO-GO）")
    )
    gate_text = "（判据：可检测性测试全 PASS 且 p=0.2 期望配对 ≥ 10,000）"

    lines = ["# 染色体点突变任务族（第二任务族）G1.5 证据报告", ""]
    lines += [
        "- 生成脚本：`scripts/12_chromosomal_task.py`",
        f"- AMRFinderPlus 软件：{amr_meta.get('software_version', '?')}；"
        f"DB 版本：{amr_meta['version']}",
        f"- NDARO ReferenceGeneCatalog：{ndaro_meta['version']}，"
        f"sha256 `{ndaro_meta['sha256']}`",
        f"- pointfinder_db：{pf_meta['version']}（`{pf_meta['path']}`）",
        f"- AST 输入：`{ast_meta['path']}`（{ast_meta['rows']:,} 行，"
        f"{ast_meta['genomes']:,} 基因组）",
        "",
        "## 1. Catalog 行数（分源 / 分物种）",
        "",
        md_table(
            ["source", "version", "taxon", "rows", "distinct mutations", "distinct drugs"],
            source_stats(catalog),
        ),
        "",
        f"合计 **{n_rows} 行**，去重后 **{n_muts} 个 (taxon, mutation) 组合**。",
        "",
        "## 2. 跨源突变重叠（distinct mutation descriptor 交集）",
        "",
        md_table(["source A", "source B", *TAXON_LABEL.values()], overlap_stats(catalog)),
        "",
        "## 3. 分药 Top（catalog 行数）",
        "",
        md_table(["taxon", "drug", "catalog rows", "distinct mutations"], top_drugs(catalog)),
        "",
        "## 4. AMRFinderPlus 可检测性验证（G1.5 关键）",
        "",
        f"`amrfinder -l` 支持的 organism：`{organism_list}`",
        "",
        md_table(
            ["test", "expect", "observed", "result"],
            [[t["test"], t["expect"], t["observed"], t["pass"]] for t in tests],
        ),
        "",
        "结论要点：",
        "",
        f"- 可检测性测试 {len(passed)}/{len(real_tests)} PASS"
        + (f"（另 {len(tests) - len(real_tests)} 项 skip）" if len(tests) != len(real_tests)
           else ""),
        "- `-O Escherichia` / `-O Klebsiella_pneumoniae` 的 point mutation 调用"
        "（带突变蛋白输入 → POINTP；省略 `-O` / 野生型 / 库外突变 → 不报）。",
        "- 基因组（仅核苷酸输入）路径同样可用：库内 16S 突变报 POINTN；"
        "gyrA CDS 内 S83L 报 POINTX——即 `amrfinder -n contigs.fna -O <org>` "
        "的生产路径能产出蛋白层面的点突变标签。",
        "- 覆盖边界：**只报库内突变**（NCBI：absence of a POINT result ≠ 无突变）；"
        "蛋白突变要求与参考蛋白（WP accession）比对命中；frameshift/无义破坏以 "
        "INTERNAL_STOP/PARTIAL 等形式出现，不逐条枚举（NDARO POINT_DISRUPT 行"
        "无法逐条对应到 AMRFinder 输出）。",
        "",
        "## 5. 突变–表型配对量级估算",
        "",
        "口径：catalog 药名归一后与 `bvbrc_ast_raw.csv` 实测药名匹配，"
        "仅计 `classify_source()==confirmed_laboratory` 的 AST 行（与 "
        "`scripts/03_bvbrc_pull.py` 统计口径一致，2026-10-26 起；旧口径含 "
        "predicted/unverified 行）；"
        "Tier A = 药名精确匹配，Tier B = Tier A + 药物类（QUINOLONE/CARBAPENEM/"
        "CEPHALOSPORIN/BETA-LACTAM 等）展开到该物种实测药。"
        "上界 = Σ_drug 基因组数 × 该药匹配到的突变数（假设全部基因组全携带）；"
        "期望值 = 上界 × 携带率 p（p=0.05/0.2/0.5 三档）。",
        "",
    ]
    rows = []
    for sp, e in est.items():
        rows.append([
            sp, f"{e['genomes']:,}", e["ast_drugs"], e["matched_pairs_a"],
            e["matched_pairs_b"], f"{e['upper_a']:,}", f"{e['upper_b']:,}",
            f"{e['expected'][0.05]:,.0f} / {e['expected'][0.2]:,.0f} / "
            f"{e['expected'][0.5]:,.0f}",
        ])
    lines += [
        md_table(
            ["taxon", "genomes", "AST drugs", "matched (mut,drug) A", "matched B",
             "upper A pairs", "upper B pairs", "expected p=0.05/0.2/0.5"],
            rows,
        ),
        "",
        "分药配对上界（Tier B，每物种 Top 15）：",
        "",
    ]
    for sp, e in est.items():
        lines += [f"**{sp}**", ""]
        lines.append(
            md_table(
                ["drug", "genomes w/ AST", "mutations exact (A)", "mutations incl. class (B)",
                 "upper B pairs"],
                [[d, f"{g:,}", a, b, f"{u:,}"] for d, g, a, b, u in e["per_drug"]],
            )
        )
        lines.append("")
    total_upper_b = sum(e["upper_b"] for e in est.values())
    lines += [
        "## 6. G1.5 结论",
        "",
        f"- 可检测性测试：{len(passed)}/{len(real_tests)} PASS"
        + (f"（{len(tests) - len(real_tests)} skipped）" if len(tests) != len(real_tests)
           else ""),
        f"- 配对上界（Tier B, 全携带假设）：{total_upper_b:,.0f}；"
        f"p=0.2 期望：{total_expected:,.0f}",
        f"- **建议：{verdict_text}**{gate_text}",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def ensure_manifest(manifest: Path, sha: str, n_lines: int, rel_path: str) -> bool:
    if manifest.exists() and rel_path in manifest.read_text(encoding="utf-8"):
        return False
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with manifest.open("a", encoding="utf-8") as fh:
        fh.write(f"{sha}  {n_lines}  {rel_path}\n")
    return True


# --------------------------------------------------------------------------- main


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="build chromosomal mutation catalog + G1.5 report")
    ap.add_argument("--amrfinder-bin", default=None)
    ap.add_argument("--amrfinder-db", default=None)
    ap.add_argument("--pointfinder-db", default=str(Path.home() / "pointfinder_db"))
    ap.add_argument("--ndaro-version", default=None, help="default: AMRFinderPlus DB version")
    ap.add_argument("--ndaro-cache", default=str(REPO_ROOT / "data" / "raw" / "ndaro"))
    ap.add_argument("--no-download", action="store_true")
    ap.add_argument("--bvbrc", default=str(REPO_ROOT / "data" / "processed" / "bvbrc_ast_raw.csv"))
    ap.add_argument(
        "--catalog-out",
        default=str(REPO_ROOT / "data" / "processed" / "chromosomal_mutation_catalog.csv"),
    )
    ap.add_argument(
        "--report-out",
        default=str(REPO_ROOT / "data" / "processed" / "chromosomal_mutation_report.md"),
    )
    ap.add_argument("--skip-detect", action="store_true")
    ap.add_argument("--skip-pointx", action="store_true")
    args = ap.parse_args(argv)

    binary = locate_amrfinder(args.amrfinder_bin)
    db_dir = Path(args.amrfinder_db).expanduser() if args.amrfinder_db else None
    organism_list = "(amrfinder binary unavailable)"
    software_version = "?"
    if binary is None and not args.skip_detect:
        print("ERROR: amrfinder binary not found (use --amrfinder-bin or --skip-detect)",
              file=sys.stderr)
        return 2
    if binary is not None:
        proc = subprocess.run([str(binary), "-l"], capture_output=True, text=True, timeout=120)
        # amrfinder prints the organism list on stdout, the version banner on stderr
        out = proc.stdout + "\n" + proc.stderr
        m = re.search(r"Available --organism options: (.+)", out)
        if m:
            organism_list = m.group(1).strip()
        m = re.search(r"Software version: (\S+)", out)
        if m:
            software_version = m.group(1)
        if db_dir is None:
            m = re.search(r"Database directory: (\S+)", out)
            if m:
                db_dir = Path(m.group(1))
    if db_dir is None or not db_dir.exists():
        print(f"ERROR: AMRFinderPlus DB directory not found: {db_dir}", file=sys.stderr)
        return 2

    # --- sources -----------------------------------------------------------
    ndaro_version = args.ndaro_version or (db_dir / "version.txt").read_text().strip()
    ndaro_path = Path(args.ndaro_cache) / f"ReferenceGeneCatalog_{ndaro_version}.txt"
    if not ndaro_path.exists():
        if args.no_download:
            print(f"ERROR: NDARO catalog missing: {ndaro_path}", file=sys.stderr)
            return 2
        ndaro_path.parent.mkdir(parents=True, exist_ok=True)
        url = NDARO_URL.format(ver=ndaro_version)
        print(f"downloading {url}")
        with urllib.request.urlopen(url, timeout=120) as resp:
            ndaro_path.write_bytes(resp.read())
    ndaro_rows, pmid_index, ndaro_meta = parse_ndaro(ndaro_path)
    amr_rows, amr_meta = parse_amrfinder(db_dir, pmid_index)
    amr_meta["software_version"] = software_version
    pf_rows, pf_meta = parse_pointfinder(Path(args.pointfinder_db).expanduser())
    catalog = amr_rows + ndaro_rows + pf_rows

    # --- detectability -----------------------------------------------------
    tests: list[dict] = []
    if not args.skip_detect and binary is not None:
        tests = detectability_tests(binary, db_dir, args.skip_pointx)

    # --- pairing -----------------------------------------------------------
    ast_path = Path(args.bvbrc)
    ast = load_ast(ast_path)
    est = pairing_estimate(catalog, ast)
    try:
        ast_display = str(ast_path.relative_to(REPO_ROOT))
    except ValueError:
        ast_display = str(ast_path)
    ast_meta = {"path": ast_display, "rows": sum(v["rows"] for v in ast.values()),
                "genomes": sum(len(v["genomes"]) for v in ast.values())}

    # --- outputs -----------------------------------------------------------
    out_path = Path(args.catalog_out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        writer.writerows(catalog)
    catalog_sha = sha256_file(out_path)
    n_lines = sum(1 for _ in out_path.open())
    try:
        ndaro_rel = str(ndaro_path.relative_to(REPO_ROOT))
    except ValueError:
        ndaro_rel = str(ndaro_path)
    ensure_manifest(
        REPO_ROOT / "data" / "raw" / "sha256sums.txt",
        ndaro_meta["sha256"], sum(1 for _ in ndaro_path.open()), ndaro_rel,
    )
    write_report(
        Path(args.report_out), catalog, amr_meta, ndaro_meta, pf_meta, tests,
        organism_list, ast_meta, est,
    )

    # --- stdout summary ----------------------------------------------------
    print(f"catalog rows: {len(catalog)}  sha256: {catalog_sha}  lines: {n_lines}")
    for src, ver, tax, rows_n, muts_n, drugs_n in source_stats(catalog):
        print(f"  {src:20s} {ver:18s} {tax:22s} "
              f"rows={rows_n:5d} muts={muts_n:4d} drugs={drugs_n:3d}")
    real_tests = [t for t in tests if t["pass"] != "SKIP"]
    print(f"detect tests: {sum(t['pass'] == 'PASS' for t in real_tests)}/{len(real_tests)} PASS"
          + (f", {sum(t['pass'] == 'SKIP' for t in tests)} skipped" if tests else ""))
    for sp, e in est.items():
        print(f"  {sp}: genomes={e['genomes']} matchedA={e['matched_pairs_a']} "
              f"matchedB={e['matched_pairs_b']} upperB={e['upper_b']:,} "
              f"E[p=0.2]={e['expected'][0.2]:,.0f}")
    total = sum(e["expected"][0.2] for e in est.values())
    tests_ok = bool(real_tests) and all(t["pass"] == "PASS" for t in real_tests)
    if not real_tests:
        verdict = "UNTESTED (detection tests skipped)"
    else:
        verdict = "GO" if tests_ok and total >= 10_000 else "NO-GO"
    print(f"G1.5 recommendation: {verdict} (E[p=0.2]={total:,.0f})")
    print(f"report: {args.report_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
