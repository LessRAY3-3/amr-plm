#!/usr/bin/env python3
"""Build data/processed/kpc2_directed_evolution_trajectory.csv (76-row trajectory table).

Naming note (2026-10-26): this processed trajectory table is deliberately
_distinct_ from the raw 37-row beneficial gold set at
data/raw/kpc2/kpc2_directed_evolution.csv (stage-5 G3b labels, sequential
precursor numbering). Both used to share one filename; the processed table
now carries an explicit `..._trajectory` name.

Source: Dabos L, Nedjari I, Couce A. "Cryptic phenotypic variation emerges
rapidly during the adaptive evolution of a carbapenemase." Nat Ecol Evol
2026;10(3):439-451. doi:10.1038/s41559-025-02804-6 (PMID 40739338).

Files consumed (downloaded on demand into data/raw/kpc2/):
  - 41559_2025_2804_MOESM1_ESM.pdf  Supplementary Information (Supp. Tables 1-2)
  - 41559_2025_2804_MOESM4_ESM.xlsx Source Data (per-figure sheets)
  - blaKPC-2 CDS (NCBI KF724506 / AHH27801) for nucleotide validation

Supplementary Table 2 (18 trajectories x 4 rounds matrix) is a raster image
inside the SI PDF with no text layer.  Its cell contents are embedded below
in TABLE2 as a manual transcription (Apple Vision OCR + visual reading), and
every cell is re-validated on each run against the KPC-2 CDS: reference base,
codon effect and agreement with the printed amino-acid column.

One row per (trajectory, round, new amino-acid substitution); rounds without
a new substitution get a single row with mutation="none".  Rounds before a
duplicate line was founded are marked cell_type=inherited_pre_founding.

Known paper-internal issues, recorded as printed (see data/README.md):
  - D4 R2 prints "c600t" for A201V; on the KPC-2 CDS Ala200->Val requires
    c599t (GCG->GTG), so the printed nucleotide is a typo.
  - H5 R1 (and Supp. Table 1) print S196Y while L3 R2 prints S197Y for the
    same precursor change Ser196->Tyr; both kept as printed per cell.
"""

from __future__ import annotations

import csv
import hashlib
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RAW = REPO / "data" / "raw" / "kpc2"
# Processed trajectory table vs raw beneficial gold: same stem once collided.
# The gold (37 unique Fig. 5B beneficial substitutions, sequential precursor
# numbering) keeps its raw path; this producer writes the explicit trajectory
# name only.
TRAJECTORY_NAME = "kpc2_directed_evolution_trajectory.csv"
RAW_GOLD_NAME = "kpc2_directed_evolution.csv"
TRAJECTORY_COLUMNS = [
    "mutation", "trajectory", "step", "trajectory_group", "founded_round",
    "cell_type", "wt_aa", "mut_aa", "position", "position_precursor",
    "nt_change", "all_nt_changes", "synonymous_nt_changes",
    "cumulative_genotype", "genotype_label", "caz_mic", "caz_mic_fig3a",
    "ctx_mic", "cox_mic", "imi_mic", "nsyn_cum", "syn_cum",
    "stability_proxy", "growth_rate", "cat_eff", "delta_kcat", "delta_stab",
    "beneficial_first_round", "grantham", "source",
]

SI_PDF_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41559-025-02804-6/MediaObjects/41559_2025_2804_MOESM1_ESM.pdf"
)
SOURCE_XLSX_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41559-025-02804-6/MediaObjects/41559_2025_2804_MOESM4_ESM.xlsx"
)
CDS_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id=KF724506&rettype=fasta_cds_na&retmode=text"
)
CDS_NAME = "KF724506_blaKPC-2_cds.fasta"

SOURCE_TAG = (
    "Dabos et al. Nat Ecol Evol 2026 doi:10.1038/s41559-025-02804-6; "
    "SI Supp. Table 2 + Source Data"
)

# --------------------------------------------------------------------------
# Supplementary Table 2, transcribed cell-by-cell (line -> round ->
# (nucleotide changes, amino-acid changes, CAZ MIC)).  None = no data.
# Amino-acid numbering is the paper's Ambler-style KPC numbering; nucleotide
# positions are blaKPC-2 CDS coordinates (validated against the CDS).
# --------------------------------------------------------------------------
FOUNDED_ROUND = {
    "D1": 1, "D3": 1, "D4": 1, "D6": 1, "D7": 1, "H1": 1, "H5": 1, "L1": 1, "S1": 1,
    "D5": 2, "H3": 2, "H4": 2, "L2": 2, "L3": 2, "S3": 2,
    "D2": 3, "H2": 3,
    "S2": 4,
}
ORDER = (
    [f"D{i}" for i in range(1, 8)]
    + [f"H{i}" for i in range(1, 6)]
    + [f"L{i}" for i in range(1, 4)]
    + [f"S{i}" for i in range(1, 4)]
)
GROUP = {
    **{f"D{i}": "D179Y" for i in range(1, 8)},
    **{f"H{i}": "H274Y" for i in range(1, 6)},
    **{f"L{i}": "L169P" for i in range(1, 4)},
    **{f"S{i}": "S171P" for i in range(1, 4)},
}
TABLE2: dict[str, dict[int, tuple[str, str, int] | None]] = {
    "D1": {1: ("g532t", "D179Y", 512), 2: ("c735t, t775a", "L260M", 1024),
           3: ("c512a, t618a, c735t", "A172D, F207L", 1024), 4: None},
    "D2": {1: ("g532t", "D179Y", 512), 2: ("c735t, t775a", "L260M", 1024),
           3: ("g436a", "G147R", 1024), 4: None},
    "D3": {1: ("c73a, a105g, c204t, g532t", "L28M, D179Y", 512),
           2: ("c278t, g666a", "P94L", 1024), 3: ("g546t", "none", 1024), 4: None},
    "D4": {1: ("c275t, g532t", "T93I, D179Y", 256), 2: ("c600t, c654t", "A201V", 128),
           3: ("c361t, c527t", "A177V", 128), 4: ("g267a", "none", 128)},
    "D5": {1: ("c275t, g532t", "T93I, D179Y", 256), 2: ("c725t", "T243M", 256),
           3: ("t771a", "none", 256), 4: None},
    "D6": {1: ("t58c, c128t, a533c", "F23L, S43F, D179A", 512),
           2: ("c278t, c279t, g300a", "P94L", 1024),
           3: ("c117g, c199a, t775c", "D39E, L68M", 1024), 4: ("c507t", "none", 1024)},
    "D7": {1: ("g488a, g532a", "R164H, D179N", 256), 2: ("a500g", "E168G", 1024),
           3: ("c278a", "P94H", 1024), 4: ("c71t", "A27V", 1024)},
    "H1": {1: ("c814t", "H274Y", 256), 2: ("t716c", "V240A", 2048),
           3: ("g304c", "V103L", 2048), 4: None},
    "H2": {1: ("c814t", "H274Y", 256), 2: ("t716c", "V240A", 2048),
           3: ("t236a", "V80E", 4096), 4: ("none", "none", 4096)},
    "H3": {1: ("c814t", "H274Y", 256), 2: ("c496a, t843c", "L167M", 256),
           3: ("g455a", "R153H", 256), 4: None},
    "H4": {1: ("c814t", "H274Y", 256), 2: ("c32a", "S14Y", 256), 3: None, 4: None},
    "H5": {1: ("c587a, c814t", "S196Y, H274Y", 512), 2: ("t716c", "V240A", 1024),
           3: ("t331c, t621c", "Y112H", 1024), 4: ("c195t", "none", 1024)},
    "L1": {1: ("t503c", "L169P", 256),
           2: ("c73a, c227t, c663t, c853t", "L28M, A77V, L287F", 256),
           3: ("a500g, g666a", "E168G", 256), 4: ("t738c", "none", 256)},
    "L2": {1: ("t503c", "L169P", 256), 2: ("c278t", "P94L", 512),
           3: ("g501t", "E168D", 512), 4: None},
    "L3": {1: ("t503c", "L169P", 256), 2: ("c587a, c814t", "S197Y, H274Y", 512),
           3: ("none", "none", 512), 4: None},
    "S1": {1: ("c278t, t508c", "P94L, S171P", 512), 2: ("a42g, t716c", "V240A", 1024),
           3: ("g147a, t768a", "M49I", 2048), 4: ("c94t", "P32S", 1024)},
    "S2": {1: ("c278t, t508c", "P94L, S171P", 512), 2: ("a42g, t716c", "V240A", 1024),
           3: ("g147a, t768a", "M49I", 2048), 4: ("g22a, c496t", "V11I", 2048)},
    "S3": {1: ("c278t, t508c", "P94L, S171P", 512), 2: ("g822t, a881g", "E276D", 1024),
           3: ("g675c, g879a", "none", 1024), 4: None},
}

# Source Data, Fig. 5B bottom: beneficial substitutions with first round and
# Grantham distance.  Positions are blaKPC-2 precursor coordinates (raw CDS),
# i.e. NOT the paper's Ambler-style numbering used in Supp. Table 2.
FIG5B = [
    ("D178A", 126, "1"), ("D178N", 23, "1"), ("D178Y", 160, "1"),
    ("H272Y", 83, "1"), ("S170P", 74, "1"), ("F20L", 22, "1*"),
    ("L168P", 98, "1*"), ("P93L", 98, "1*"), ("R163H", 29, "1*"),
    ("S196Y", 144, "1*"), ("S43F", 155, "1*"), ("T92I", 33, "1*"),
    ("A200V", 64, "2"), ("A76V", 64, "2"), ("E167G", 98, "2"),
    ("E274D", 45, "2"), ("L166M", 15, "2"), ("L259M", 15, "2"),
    ("L25M", 15, "2"), ("L285F", 22, "2"), ("P93L", 98, "2"),
    ("V239A", 64, "2"), ("A171D", 126, "3"), ("A176V", 64, "3"),
    ("D39E", 45, "3"), ("E167D", 45, "3"), ("E167G", 98, "3"),
    ("F206L", 22, "3"), ("G146R", 125, "3"), ("L67M", 15, "3"),
    ("M49I", 10, "3"), ("P93H", 77, "3"), ("R152H", 29, "3"),
    ("V102L", 32, "3"), ("V79E", 121, "3"), ("Y111H", 83, "3"),
    ("P32S", 74, "4"), ("V8I", 29, "4"), ("A24V", 64, "4"),
]

# Exact validate() messages caused by the D4 R2 paper typo (printed c600t;
# the CDS needs c599t for A201V). Only these strings are tolerated -- any
# other D4 R2 problem is a fresh transcription error and fails the run.
KNOWN_PAPER_TYPOS = {
    "D4 R2: ref base mismatch c600t (CDS has g)",
    "D4 R2: nt-derived nonsyn [] != paper aa [('A', 201, 'V')]",
}


def _round_order(rnd: str) -> tuple[int, str]:
    """Sort key for Fig. 5B round labels; "1*" is round 1 (asterisk = footnote)."""
    return (int(str(rnd).rstrip("*").strip() or 0), str(rnd))


NT_RE = re.compile(r"([acgt])(\d+)([acgt])")
AA_RE = re.compile(r"([A-Z])(\d+)([A-Z])")

CODON_TABLE: dict[str, str] = {}
_bases, _aas, _i = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON_TABLE[_a + _b + _c] = _aas[_i]
            _i += 1


def translate(seq: str) -> str:
    return "".join(CODON_TABLE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))


def fetch(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {url} -> {dest.name}")
    req = urllib.request.Request(url, headers={"User-Agent": "amr-plm-data/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        dest.write_bytes(r.read())


def load_cds(path: Path) -> str:
    """Extract the blaKPC-2 CDS from a multi-CDS fasta_cds_na dump."""
    seqs: list[tuple[str, str]] = []
    header, buf = "", []
    for ln in path.read_text().splitlines():
        if ln.startswith(">"):
            if header:
                seqs.append((header, "".join(buf)))
            header, buf = ln, []
        else:
            buf.append(ln.strip())
    if header:
        seqs.append((header, "".join(buf)))
    hits = [(h, s) for h, s in seqs if "blaKPC-2" in h]
    if len(hits) != 1:
        raise SystemExit(f"expected exactly one blaKPC-2 CDS, found {len(hits)}")
    seq = hits[0][1].upper()
    if len(seq) % 3:
        raise SystemExit(f"CDS length {len(seq)} not a multiple of 3")
    return seq


def cell_effects(cds: str, nts: list[str]) -> tuple[dict[int, tuple[str, str]], list[str], dict[int, str]]:
    """Apply nt changes; return ({codon: (wt, mut)}, errors, {codon: nt_change})."""
    errs: list[str] = []
    news = list(cds)
    by_codon: dict[int, str] = {}
    for ch in nts:
        m = NT_RE.fullmatch(ch)
        if not m:
            errs.append(f"unparsed nt token {ch!r}")
            continue
        ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        if not 1 <= pos <= len(cds):
            errs.append(f"out of range {ch}")
            continue
        if cds[pos - 1].lower() != ref:
            errs.append(f"ref base mismatch {ch} (CDS has {cds[pos - 1].lower()})")
        news[pos - 1] = alt.upper()
        by_codon[(pos - 1) // 3 + 1] = ch
    mutated = "".join(news)
    eff: dict[int, tuple[str, str]] = {}
    for codon in by_codon:
        c = codon - 1
        eff[codon] = (translate(cds[c * 3:c * 3 + 3]), translate(mutated[c * 3:c * 3 + 3]))
    return eff, errs, by_codon


def validate(cds: str) -> list[str]:
    problems: list[str] = []
    for line in ORDER:
        for rnd in (1, 2, 3, 4):
            cell = TABLE2[line][rnd]
            if cell is None:
                continue
            nt_str, aa_str, _ = cell
            nts = [] if nt_str == "none" else [x.strip() for x in nt_str.split(",")]
            eff, errs, _ = cell_effects(cds, nts)
            problems += [f"{line} R{rnd}: {e}" for e in errs]
            nonsyn = {k: v for k, v in eff.items() if v[0] != v[1]}
            aa_list = [] if aa_str == "none" else [x.strip() for x in aa_str.split(",")]
            parsed = []
            for a in aa_list:
                m = AA_RE.fullmatch(a)
                if not m:
                    problems.append(f"{line} R{rnd}: bad aa token {a!r}")
                    continue
                parsed.append((m.group(1), int(m.group(2)), m.group(3)))
            if len(parsed) != len(nonsyn):
                problems.append(
                    f"{line} R{rnd}: nt-derived nonsyn {sorted(nonsyn.items())} "
                    f"!= paper aa {parsed}"
                )
                continue
            used: set[int] = set()
            for wt, pos, mut in parsed:
                cands = [
                    k for k, (w, mt) in nonsyn.items() if (w, mt) == (wt, mut) and k not in used
                ]
                if not cands:
                    problems.append(
                        f"{line} R{rnd}: no nt codon explains {wt}{pos}{mut} "
                        f"(candidates {sorted(nonsyn.items())})"
                    )
                elif len(cands) > 1:
                    problems.append(
                        f"{line} R{rnd}: {wt}{pos}{mut} maps to multiple nt codons "
                        f"{sorted(cands)} (nt effects {sorted(nonsyn.items())}); "
                        "assign the codon manually instead of auto-picking"
                    )
                else:
                    used.add(cands[0])
    return problems


def fig5b_first_round_map() -> dict[tuple[int, str, str], tuple[str, int]]:
    """Fig. 5B duplicate keys (P93L, E167G) keep the earliest round.

    Keys are sequential precursor coordinates (pos, wt, mut) -- the Source
    Data numbering, NOT the paper's Ambler-style positions used in TABLE2.
    """
    fig5b: dict[tuple[int, str, str], tuple[str, int]] = {}
    for sub, g, rnd in FIG5B:
        m = AA_RE.fullmatch(sub)
        if m is None:
            raise ValueError(f"bad FIG5B substitution token: {sub!r}")
        key = (int(m.group(2)), m.group(1), m.group(3))
        prev = fig5b.get(key)
        if prev is None or _round_order(rnd) < _round_order(prev[0]):
            fig5b[key] = (rnd, g)
    return fig5b


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    fetch(SI_PDF_URL, RAW / "41559_2025_2804_MOESM1_ESM.pdf")
    fetch(SOURCE_XLSX_URL, RAW / "41559_2025_2804_MOESM4_ESM.xlsx")
    fetch(CDS_URL, RAW / CDS_NAME)
    cds = load_cds(RAW / CDS_NAME)

    problems = validate(cds)
    known = [p for p in problems if p in KNOWN_PAPER_TYPOS]
    unexpected = [p for p in problems if p not in KNOWN_PAPER_TYPOS]
    if unexpected:
        print("VALIDATION PROBLEMS:", file=sys.stderr)
        for p in unexpected:
            print("  " + p, file=sys.stderr)
        return 1
    print(f"validation OK ({len(known)} known paper-typo note(s) on D4 R2)")

    xl = pd.ExcelFile(RAW / "41559_2025_2804_MOESM4_ESM.xlsx")

    # Fig. 3 source data: per-strain, per-round counts + multi-drug MIC panel
    f3 = xl.parse("Fig.3", header=None).iloc[2:, 1:10].copy()
    f3.columns = ["strain", "round", "nsyn", "syn", "total", "CAZ", "CTX", "COX", "IMI"]
    f3 = f3.dropna(subset=["strain"])
    fig3 = {(str(r.strain), int(r.round)): r for r in f3.itertuples(index=False)}

    # Fig. 4 source data: stability / growth / catalytic efficiency / CAZ MIC
    # (names in row 2 cols 2-10; blocks: stability rows 3-7, growth 8-12,
    #  cat. eff. 13-17, CAZ MIC 18-22 — rounds 0..4)
    f4 = xl.parse("Fig.4", header=None)
    f4_lines = list(f4.iloc[2, 2:11])
    fig4: dict[tuple[str, int], dict[str, float]] = {}
    for kind, start in {"stability": 3, "growth": 8, "cat_eff": 13, "caz": 18}.items():
        for j, name in enumerate(f4_lines):
            if pd.isna(name):
                continue
            for k in range(5):
                val = f4.iloc[start + k, 2 + j]
                if not pd.isna(val):
                    fig4.setdefault((str(name), k), {})[kind] = float(val)

    # Ext. Data Fig. 6: delta kcat / delta stability keyed by line + genotype label
    f6 = xl.parse("Ext. Data Fig.6", header=None)
    ed6: dict[tuple[str, str], dict[str, float]] = {}
    for r in f6.iloc[1:].itertuples(index=False):
        if pd.isna(r[5]):
            continue
        ed6[(str(r[4]), str(r[5]))] = {"dmic": r[0], "dkcat": r[1], "dstab": r[2]}

    def ed6_lookup(line: str, label: str) -> dict[str, float]:
        hit = ed6.get((line, label))
        if hit is not None:
            return hit
        # one paper label scrambles letter order (S1 "SPVM" vs "PSVM")
        for (ln, lb), v in ed6.items():
            if ln == line and sorted(lb) == sorted(label):
                return v
        return {}

    # Fig. 5B beneficial substitutions (precursor numbering) -> Grantham/round.
    fig5b = fig5b_first_round_map()

    fields = TRAJECTORY_COLUMNS
    rows: list[dict[str, object]] = []
    sub_strings: set[str] = set()
    sub_precursor: set[tuple[int, str, str]] = set()

    for line in ORDER:
        cumulative: list[tuple[str, int, str]] = []  # (wt, paper_pos, mut)
        for rnd in (1, 2, 3, 4):
            cell = TABLE2[line][rnd]
            if cell is None:
                continue
            nt_str, aa_str, caz = cell
            nts = [] if nt_str == "none" else [x.strip() for x in nt_str.split(",")]
            eff, errs, by_codon = cell_effects(cds, nts)
            if errs and not (line == "D4" and rnd == 2):
                raise SystemExit(f"{line} R{rnd}: {errs}")
            nonsyn_pos = {k for k, v in eff.items() if v[0] != v[1]}
            syn_nts = [ch for ch in nts
                       if (int(NT_RE.fullmatch(ch).group(2)) - 1) // 3 + 1 not in nonsyn_pos]
            aa_list = [] if aa_str == "none" else [x.strip() for x in aa_str.split(",")]
            cell_type = "acquired" if rnd >= FOUNDED_ROUND[line] else "inherited_pre_founding"
            f3r = fig3.get((line, rnd))
            f4r = fig4.get((line, rnd), {})

            subs: list[tuple[str, int, str, int, str]] = []
            for a in aa_list:
                m = AA_RE.fullmatch(a)
                wt, pos, mut = m.group(1), int(m.group(2)), m.group(3)
                cands = [k for k, (w, mt) in eff.items() if (w, mt) == (wt, mut)]
                if len(cands) > 1:
                    raise SystemExit(
                        f"{line} R{rnd}: {a} maps to multiple nt codons {sorted(cands)}; "
                        "assign the codon manually instead of auto-picking"
                    )
                codon = cands[0] if cands else None
                nt_change = by_codon.get(codon, "") if codon else ""
                if codon is None:
                    if (line, rnd, a) == ("D4", 2, "A201V"):
                        # paper prints c600t; on the CDS Ala200->Val is c599t
                        codon, nt_change = 200, "c600t"
                    else:
                        raise SystemExit(f"{line} R{rnd}: cannot map {a} to a codon")
                subs.append((wt, pos, mut, codon, nt_change))

            base = dict(
                trajectory=line, step=rnd, trajectory_group=GROUP[line],
                founded_round=FOUNDED_ROUND[line], cell_type=cell_type,
                all_nt_changes=nt_str, synonymous_nt_changes=",".join(syn_nts),
                caz_mic=caz,
                caz_mic_fig3a="" if f3r is None or pd.isna(f3r.CAZ) else int(f3r.CAZ),
                ctx_mic="" if f3r is None or pd.isna(f3r.CTX) else f3r.CTX,
                cox_mic="" if f3r is None or pd.isna(f3r.COX) else f3r.COX,
                imi_mic="" if f3r is None or pd.isna(f3r.IMI) else f3r.IMI,
                nsyn_cum="" if f3r is None or pd.isna(f3r.nsyn) else int(f3r.nsyn),
                syn_cum="" if f3r is None or pd.isna(f3r.syn) else int(f3r.syn),
                stability_proxy=f4r.get("stability", ""),
                growth_rate=f4r.get("growth", ""),
                cat_eff=f4r.get("cat_eff", ""),
                source=SOURCE_TAG,
            )

            def emit(mutation, wt, mut, pos, codon, nt_change, geno_so_far):
                label = "".join(w[0] for w in geno_so_far)
                d = ed6_lookup(line, label)
                gk = (codon, wt, mut) if codon else None
                first_round, gr = fig5b.get(gk, ("", "")) if gk else ("", "")
                rows.append({
                    **base,
                    "mutation": mutation, "wt_aa": wt, "mut_aa": mut,
                    "position": pos, "position_precursor": codon,
                    "nt_change": nt_change,
                    "cumulative_genotype": ";".join(
                        f"{w}{p}{m}" for w, p, m in geno_so_far
                    ),
                    "genotype_label": label,
                    "delta_kcat": d.get("dkcat", ""),
                    "delta_stab": d.get("dstab", ""),
                    "beneficial_first_round": first_round,
                    "grantham": gr,
                })

            if not subs:
                emit("none", "", "", "", "", "", cumulative)
            for wt, pos, mut, codon, nt_change in subs:
                emit(f"{wt}{pos}{mut}", wt, mut, pos, codon, nt_change,
                     cumulative + [(wt, pos, mut)])
                cumulative.append((wt, pos, mut))
                sub_strings.add(f"{wt}{pos}{mut}")
                sub_precursor.add((codon, wt, mut))

    out = REPO / "data" / "processed" / TRAJECTORY_NAME
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    cells = sum(1 for ln in ORDER for r in (1, 2, 3, 4) if TABLE2[ln][r] is not None)
    print(f"wrote {out}")
    print(f"rows={len(rows)} trajectories={len(ORDER)} cells={cells}")
    print(f"distinct mutation strings={len(sub_strings)} "
          f"distinct precursor-level changes={len(sub_precursor)}")
    for f in ["41559_2025_2804_MOESM1_ESM.pdf", "41559_2025_2804_MOESM4_ESM.xlsx", CDS_NAME]:
        p = RAW / f
        print(f"  raw {f}: sha256={hashlib.sha256(p.read_bytes()).hexdigest()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
