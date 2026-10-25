#!/usr/bin/env python3
"""Build data/processed/clinical_variant_panel.csv.

Merges four sources into one variant-level panel (one row per variant x
mutation x source):

  a) NCBI Pathogen Detection Reference Gene Catalog (all blaKPC alleles).
     FTP: ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/Data/latest/
     ReferenceGeneCatalog.txt (db 2026-08-07.1), plus every allele's RefSeq
     protein (NCBI efetch) diffed against the KPC-2 reference to recover
     per-position mutations (KPC-2 precursor coordinates).
  b) data/processed/bldb_mutations.csv (repo, 50 curated BLDB rows,
     TEM/CTX-M/KPC, Ambler numbering).
  c) Hobson et al. AAC 2022 doi:10.1128/aac.00447-22 (PMID 35980232,
     PMC9487638): Table 1 = the 65 CAZ-AVI-resistant KPC variants out of 126
     NCBI variants (July 2022), with mutations grouped by structural region
     (Ambler numbering).  Full text fetched from the legacy PMC URL because
     pmc.ncbi.nlm.nih.gov currently serves a reCAPTCHA interstitial.
  d) Karaiskos et al. Antibiotics 2025;14(5):528 (PMC12108312): no variant
     table exists in that paper; the explicit mutation-phenotype statement
     (D179Y, Omega-loop, CAZ hydrolysis up / avibactam inhibition down,
     meropenem MIC -2..9x) is transcribed from the full text, plus its
     statement that NCBI listed 131 inhibitor-resistant KPC variants
     through March 2025.

Outputs extra columns beyond the required schema: variant_type
(sub/del/ins), numbering (Ambler vs KPC-2 precursor), region (Hobson
structural region), genotype_context (full multi-mutation context),
source_ref (PMID/DOI/DB version/URL).

Downloaded raw files (catalog / Hobson HTML / Karaiskos XML / KPC protein
FASTA) get their sha256 appended to data/raw/sha256sums.txt
(scripts/12_chromosomal_task.py ensure_manifest format; new entries only,
existing lines are never overwritten).
"""

from __future__ import annotations

import csv
import hashlib
import re
import sys
import urllib.request
from pathlib import Path

from Bio import Align

REPO = Path(__file__).resolve().parents[1]
RAW = REPO / "data" / "raw" / "clinical"
OUT = REPO / "data" / "processed" / "clinical_variant_panel.csv"
BLDB = REPO / "data" / "processed" / "bldb_mutations.csv"

CATALOG_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/Data/latest/"
    "ReferenceGeneCatalog.txt"
)
# legacy PMC host serves the full text while pmc.ncbi.nlm.nih.gov shows a
# reCAPTCHA challenge to non-browser clients
HOBSON_URL = "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9487638/"
KARAISKOS_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12108312/fullTextXML"
EFETCH_PROTEIN = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

UA = "Mozilla/5.0 (X11; Linux x86_64; rv:127.0) Gecko/20100101 Firefox/127.0"
FIELDS = [
    "gene", "enzyme_variant", "position", "wt_aa", "mut_aa",
    "phenotype_evidence", "drug_context", "source", "confidence",
    "variant_type", "numbering", "region", "genotype_context", "source_ref",
]

AA_RE = re.compile(r"^([A-Z])(\d{1,3})([A-Z])$")
INS_RE = re.compile(r"^[Ii]ns_?(\d+)_([A-Z]+)$")
DEL_RE = re.compile(r"^[Dd]el_?(?:(\d+)-)?(\d+)_([A-Z]+)$")


def fetch(url: str, dest: Path, timeout: int = 180) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {dest.name}")
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        dest.write_bytes(r.read())


def fetch_kpc_proteins(accessions: list[str], dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    chunks = []
    for i in range(0, len(accessions), 100):
        batch = ",".join(accessions[i:i + 100])
        url = f"{EFETCH_PROTEIN}?db=protein&id={batch}&rettype=fasta&retmode=text"
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=180) as r:
            chunks.append(r.read().decode())
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("".join(chunks))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# line-oriented raw files get a line count in the manifest; binary ones "-"
TEXT_MANIFEST_SUFFIXES = {".txt", ".fasta", ".fa", ".csv", ".tsv", ".json"}


def manifest_lines(path: Path) -> int | str:
    if path.suffix.lower() not in TEXT_MANIFEST_SUFFIXES:
        return "-"
    with path.open("rb") as fh:
        return sum(1 for _ in fh)


def ensure_manifest(manifest: Path, sha: str, n_lines: int | str, rel_path: str) -> bool:
    """Append-only manifest (scripts/12_chromosomal_task.py format): add new
    paths, never overwrite an existing entry."""
    if manifest.exists() and rel_path in manifest.read_text(encoding="utf-8"):
        return False
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with manifest.open("a", encoding="utf-8") as fh:
        fh.write(f"{sha}  {n_lines}  {rel_path}\n")
    return True


def record_raw(path: Path) -> bool:
    """Append this raw file's sha256 to data/raw/sha256sums.txt (once)."""
    rel = str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path)
    return ensure_manifest(REPO / "data" / "raw" / "sha256sums.txt",
                           sha256_file(path), manifest_lines(path), rel)


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    header, buf = "", []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if header:
                seqs[header] = "".join(buf)
            header, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if header:
        seqs[header] = "".join(buf)
    return seqs


CODON_TABLE: dict[str, str] = {}
_bases, _aas, _i = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON_TABLE[_a + _b + _c] = _aas[_i]
            _i += 1


def kpc2_reference() -> tuple[str, str]:
    """Return (precursor protein, CDS) of KPC-2 from the cached NCBI CDS dump."""
    cds_fasta = REPO / "data" / "raw" / "kpc2" / "KF724506_blaKPC-2_cds.fasta"
    seqs, header, buf = {}, "", []
    for line in cds_fasta.read_text().splitlines():
        if line.startswith(">"):
            if header:
                seqs[header] = "".join(buf)
            header, buf = line, []
        else:
            buf.append(line.strip())
    if header:
        seqs[header] = "".join(buf)
    hits = [s for h, s in seqs.items() if "blaKPC-2" in h]
    if len(hits) != 1:
        raise SystemExit("blaKPC-2 CDS not found in cache")
    cds = hits[0].upper()
    prot = "".join(CODON_TABLE[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))
    return prot.rstrip("*"), cds


def allele_events(query: str, ref: str, aligner: Align.PairwiseAligner) -> list[tuple]:
    """Diff an allele protein against KPC-2; events in reference coordinates.

    Events: ('sub', pos, wt, mut) | ('del', pos, deleted, '') |
            ('ins', anchor_pos, '', inserted)   -- insertion after anchor.
    """
    if query == ref:
        return []
    aln = aligner.align(ref, query)[0]
    (q_blocks), (t_blocks) = aln.aligned
    i0 = i1 = 0
    events: list[tuple] = []
    for (s0, e0), (s1, e1) in zip(q_blocks, t_blocks):
        s0, e0, s1, e1 = int(s0), int(e0), int(s1), int(e1)
        if s0 > i0:
            events.append(("del", i0 + 1, ref[i0:s0], ""))
        if s1 > i1:
            events.append(("ins", i0, "", query[i1:s1]))
        for p in range(e0 - s0):
            if ref[s0 + p] != query[s1 + p]:
                events.append(("sub", s0 + p + 1, ref[s0 + p], query[s1 + p]))
        i0, i1 = e0, e1
    if i1 < len(query):
        events.append(("ins", i0, "", query[i1:]))
    if i0 < len(ref):
        events.append(("del", i0 + 1, ref[i0:], ""))
    return events


def parse_mutation_token(tok: str) -> list[tuple[str, int, str, str]]:
    """Parse one mutation token -> [(variant_type, position, wt, mut)]."""
    tok = tok.strip()
    if not tok:
        return []
    m = AA_RE.match(tok)
    if m:
        return [("sub", int(m.group(2)), m.group(1), m.group(3))]
    m = INS_RE.match(tok)
    if m:
        return [("ins", int(m.group(1)), "", m.group(2))]
    m = DEL_RE.match(tok)
    if m:
        start = int(m.group(1) or m.group(2))  # del_242_G and del_242-243_GT
        return [("del", start, m.group(3), "")]
    return []  # caller decides whether unknown tokens are fatal


def split_cell(cell: str) -> list[str]:
    return [p.strip() for p in re.split(r"/\s*", cell) if p.strip()]


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    fetch(CATALOG_URL, RAW / "ReferenceGeneCatalog.txt")
    fetch(HOBSON_URL, RAW / "hobson2022_pmc9487638.html")
    fetch(KARAISKOS_URL, RAW / "karaiskos2025_PMC12108312.xml")
    for name in ("ReferenceGeneCatalog.txt", "hobson2022_pmc9487638.html",
                 "karaiskos2025_PMC12108312.xml"):
        if record_raw(RAW / name):
            print(f"manifest + data/raw/clinical/{name}")

    # ------------------------------------------------------------------ a)
    catalog = list(csv.DictReader(
        (RAW / "ReferenceGeneCatalog.txt").open(), delimiter="\t"))
    kpc_rows = [r for r in catalog if r["gene_family"] == "blaKPC"]
    if len(kpc_rows) < 200:
        raise SystemExit(f"unexpectedly small KPC catalog: {len(kpc_rows)}")
    fetch_kpc_proteins([r["refseq_protein_accession"] for r in kpc_rows],
                       RAW / "kpc_alleles_proteins.fasta")
    if record_raw(RAW / "kpc_alleles_proteins.fasta"):
        print("manifest + data/raw/clinical/kpc_alleles_proteins.fasta")
    proteins = read_fasta(RAW / "kpc_alleles_proteins.fasta")
    ref_prot, _ = kpc2_reference()
    aligner = Align.PairwiseAligner(
        mode="global", match_score=1, mismatch_score=0,
        open_gap_score=-5, extend_gap_score=-1)

    rows: list[dict] = []
    ir_alleles = 0
    for r in kpc_rows:
        allele = r["allele"]                      # e.g. blaKPC-101
        variant = allele[3:] if allele.startswith("bla") else allele
        product = r["product_name"]
        is_ir = "inhibitor-resistant" in product.lower()
        if is_ir:
            ir_alleles += 1
        if "inhibitor-resistant" in product.lower():
            pheno = "NCBI product: inhibitor-resistant"
        elif "carbapenem-hydrolyzing" in product.lower():
            pheno = "NCBI product: carbapenem-hydrolyzing"
        else:
            pheno = "NCBI product: class A beta-lactamase (no IR claim)"
        prot = proteins[r["refseq_protein_accession"]]
        evs = allele_events(prot, ref_prot, aligner)
        if not evs:
            rows.append({
                "gene": "KPC", "enzyme_variant": variant,
                "position": "", "wt_aa": "", "mut_aa": "",
                "phenotype_evidence": pheno, "drug_context": r["subclass"],
                "source": "NCBI Pathogen Detection ReferenceGeneCatalog",
                "confidence": "high", "variant_type": "reference",
                "numbering": "KPC-2 precursor", "region": "",
                "genotype_context": "identical to KPC-2",
                "source_ref": f"db {r['db_version']}; {r['refseq_protein_accession']}",
            })
            continue
        ctx = ";".join(
            (f"{w}{p}{m}" if t == "sub"
             else (f"del_{w}@{p}" if t == "del" else f"ins{m}@after{p}"))
            for t, p, w, m in evs)
        for t, p, w, m in evs:
            rows.append({
                "gene": "KPC", "enzyme_variant": variant,
                "position": p, "wt_aa": w, "mut_aa": m,
                "phenotype_evidence": pheno, "drug_context": r["subclass"],
                "source": "NCBI Pathogen Detection ReferenceGeneCatalog",
                "confidence": "high", "variant_type": t,
                "numbering": "KPC-2 precursor", "region": "",
                "genotype_context": f"{variant}: {ctx}",
                "source_ref": f"db {r['db_version']}; {r['refseq_protein_accession']}",
            })

    # spot checks: allele compositions asserted by Hobson 2022 main text
    def events_of(variant: str) -> list[tuple]:
        rec = next(r for r in kpc_rows if r["allele"] == f"bla{variant}")
        return allele_events(proteins[rec["refseq_protein_accession"]],
                             ref_prot, aligner)

    def has_sub(variant: str, pos: int, w: str, m: str) -> bool:
        return ("sub", pos, w, m) in events_of(variant)

    problems: list[str] = []
    if not (has_sub("KPC-8", 239, "V", "G") and has_sub("KPC-8", 272, "H", "Y")):
        problems.append("KPC-8 composition != V240G+H274Y (precursor 239/272)")
    if not (has_sub("KPC-23", 239, "V", "A") and has_sub("KPC-23", 272, "H", "Y")):
        problems.append("KPC-23 composition != V240A+H274Y")
    print(f"info: KPC-31={events_of('KPC-31')} KPC-33={events_of('KPC-33')} "
          f"KPC-40={events_of('KPC-40')} (Hobson text says KPC-40=T237S-H274Y; "
          f"NCBI sequence disagrees - kept as NCBI prints it)")

    # ------------------------------------------------------------------ b)
    if not BLDB.exists():
        raise SystemExit("data/processed/bldb_mutations.csv missing")
    drug_by_family = {
        "TEM": "penicillins/cephalosporins",
        "CTX-M": "cefotaxime/cephalosporins (ESBL)",
        "KPC": "carbapenems",
    }
    bldb_n = 0
    for r in csv.DictReader(BLDB.open()):
        mut_field = (r["mutation"] or "").strip()
        if not mut_field:
            continue
        ref_txt = ";".join(x for x in [f"PMID {r['pmid']}" if r["pmid"] else "",
                                       f"DOI {r['doi']}" if r["doi"] else ""] if x)
        pheno = (r["enzyme_functional_info"] or "").strip()
        if r["enzyme_phenotype"]:
            pheno = f"{pheno} (Ambler class {r['enzyme_phenotype']})" if pheno else \
                f"Ambler class {r['enzyme_phenotype']}"
        pheno = pheno or "BLDB curated variant"
        parsed_any = False
        if mut_field.lower().startswith("c-ter"):
            m = re.search(r"C-ter\s*(\d+)([A-Z]+)(\d+)\s*deleted", mut_field, re.I)
            if m:
                parsed_any = True
                rows.append({
                    "gene": r["family"], "enzyme_variant": r["enzyme_name"],
                    "position": int(m.group(1)), "wt_aa": m.group(2), "mut_aa": "",
                    "phenotype_evidence": pheno,
                    "drug_context": drug_by_family.get(r["family"], ""),
                    "source": "BLDB", "confidence": "high", "variant_type": "del",
                    "numbering": "Ambler", "region": "",
                    "genotype_context": mut_field, "source_ref": ref_txt,
                })
        else:
            for tok in mut_field.split():
                evs = parse_mutation_token(tok)
                if not evs:
                    # BLDB prints some entries glued together (e.g. "Q25PCA"
                    # = leading substitution + unexplained trailing residues);
                    # keep the leading substitution and flag the remainder.
                    m = re.match(r"^([A-Z]\d{1,3}[A-Z])", tok)
                    if m:
                        print(f"warning: BLDB token {tok!r} partially parsed "
                              f"as {m.group(1)!r}", file=sys.stderr)
                        evs = parse_mutation_token(m.group(1))
                    else:
                        problems.append(
                            f"BLDB row not parsed: {r['enzyme_name']} {mut_field!r}")
                        continue
                parsed_any = True
                for t, p, w, m2 in evs:
                    rows.append({
                        "gene": r["family"], "enzyme_variant": r["enzyme_name"],
                        "position": p, "wt_aa": w, "mut_aa": m2,
                        "phenotype_evidence": pheno,
                        "drug_context": drug_by_family.get(r["family"], ""),
                        "source": "BLDB", "confidence": "high", "variant_type": t,
                        "numbering": "Ambler", "region": "",
                        "genotype_context": mut_field, "source_ref": ref_txt,
                    })
        if not parsed_any:
            problems.append(f"BLDB row not parsed: {r['enzyme_name']} {mut_field!r}")
        else:
            bldb_n += 1

    # ------------------------------------------------------------------ c)
    import html as html_mod
    hobson_html = (RAW / "hobson2022_pmc9487638.html").read_text(
        encoding="utf-8", errors="replace")
    if "reCAPTCHA" in hobson_html[:3000] or "Checking your browser" in hobson_html[:3000]:
        raise SystemExit(
            "blocked: Hobson 2022 full text came back as a reCAPTCHA page; "
            "delete the cached HTML and retry later")
    table_m = re.search(r"<table.*?</table>", hobson_html, re.S)
    if not table_m:
        raise SystemExit("Hobson Table 1 not found in cached HTML")
    trs = re.findall(r"<tr.*?</tr>", table_m.group(0), re.S)

    def cells(tr: str) -> list[str]:
        out = []
        for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, re.S):
            c = re.sub(r"<[^>]+>", "", c)
            out.append(html_mod.unescape(re.sub(r"\s+", " ", c)).strip())
        return out

    hobson_rows = [cells(t) for t in trs]
    header = hobson_rows[0]
    if not header[0].startswith("KPC-variant"):
        raise SystemExit(f"unexpected Hobson table header: {header}")
    regions = ["Omega loop", "Loop 237-243", "Loop 266-275", "Other mutation"]
    hobson_n = hobson_ct = 0
    for cells_row in hobson_rows[1:]:
        if len(cells_row) != 6 or not cells_row[0]:
            continue
        variant = cells_row[0].rstrip("*")
        context_parts, region_parts = [], []
        for region_name, cell in zip(regions, cells_row[2:6]):
            if not cell:
                continue
            for tok in split_cell(cell):
                evs = parse_mutation_token(tok)
                if not evs:
                    problems.append(
                        f"Hobson cell unparsed: variant={variant} tok={tok!r}")
                    continue
                for t, p, w, m in evs:
                    rows.append({
                        "gene": "KPC", "enzyme_variant": variant,
                        "position": p, "wt_aa": w, "mut_aa": m,
                        "phenotype_evidence":
                            "ceftazidime-avibactam resistant "
                            "(Hobson 2022 Table 1: 65/126 NCBI variants, Jul 2022)",
                        "drug_context": "ceftazidime-avibactam",
                        "source": "Hobson 2022 AAC", "confidence": "medium",
                        "variant_type": t, "numbering": "Ambler",
                        "region": region_name,
                        "genotype_context": "", "source_ref":
                            "doi:10.1128/aac.00447-22; PMID 35980232; PMC9487638",
                    })
                    hobson_n += 1
                    context_parts.append(tok)
                    region_parts.append(region_name)
        hobson_ct += 1
        ctx = "/".join(context_parts)
        for row in rows:
            if (row["source"] == "Hobson 2022 AAC"
                    and row["enzyme_variant"] == variant
                    and row["genotype_context"] == ""):
                row["genotype_context"] = f"{variant}: {ctx}"
    if hobson_ct != 65:
        problems.append(f"Hobson variant count {hobson_ct} != 65")

    # ------------------------------------------------------------------ d)
    kara_xml = (RAW / "karaiskos2025_PMC12108312.xml").read_text(
        encoding="utf-8", errors="replace")
    kara_text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", kara_xml))
    if "D179Y" not in kara_text:
        problems.append("Karaiskos D179Y statement not found")
    if "131 KPC variants resistant to inhibitors" not in kara_text:
        problems.append("Karaiskos '131 KPC variants' statement not found")
    rows.append({
        "gene": "KPC", "enzyme_variant": "KPC-2/KPC-3",
        "position": 179, "wt_aa": "D", "mut_aa": "Y",
        "phenotype_evidence":
            "Omega-loop mutation enhancing KPC hydrolysis of ceftazidime while "
            "reducing avibactam inhibition; restores meropenem susceptibility "
            "(MIC -2 to 9-fold)",
        "drug_context": "ceftazidime-avibactam; meropenem",
        "source": "Karaiskos 2025 Antibiotics", "confidence": "medium",
        "variant_type": "sub", "numbering": "Ambler", "region": "Omega loop",
        "genotype_context": "D179Y in KPC-2/KPC-3",
        "source_ref": "PMC12108312; Antibiotics 2025;14(5):528",
    })

    if problems:
        print("VALIDATION ISSUES:", file=sys.stderr)
        for p in problems:
            print("  " + p, file=sys.stderr)
        return 1

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)

    # ------------------------------------------------------------ summary
    from collections import Counter
    by_src = Counter(r["source"] for r in rows)
    cza_rows = [r for r in rows if "avibactam" in r["drug_context"].lower()
                or "inhibitor-resistant" in r["phenotype_evidence"].lower()]
    cza_variants = {(r["source"], r["enzyme_variant"]) for r in cza_rows}
    ir_variants = {r["enzyme_variant"] for r in rows
                   if r["source"].startswith("NCBI")
                   and "inhibitor-resistant" in r["phenotype_evidence"]}
    print(f"wrote {OUT}")
    print(f"rows={len(rows)} | by source: {dict(by_src)}")
    print(f"KPC alleles in catalog={len(kpc_rows)}; IR-labeled alleles={len(ir_variants)}")
    print(f"Hobson variants={hobson_ct} -> mutation rows={hobson_n}; "
          f"BLDB rows parsed={bldb_n}")
    print(f"CZA-related rows={len(cza_rows)}; distinct (source, variant)={len(cza_variants)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
