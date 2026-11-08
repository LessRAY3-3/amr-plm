#!/usr/bin/env python3
"""De novo bla CDS calling from BV-BRC assemblies, yielding a site-level variant table.

Why not reuse the AMRFinder catalogue: if both the reference allele catalogue and the
caller share AMRFinder's own gene panel, "new site discovered" is circular. This route
therefore localises bla CDS independently with tblastn homology search against one
curated reference protein per family, then transcribes the aligned contig segment and
differs it codon-wise against the reference. Per family exactly one hit is kept — the
single best-bitscore subject — with no consensus and no MSA, so every reported site is
traceable to one locus in one genome.

Pipeline (per genome; one tblastn query carries all families):

  (a) db       : one nucleotide BLAST database per genome under `--db`, rebuilt only
                 when the `.nin/.nsq/.nhr` trio is incomplete.
  (b) search   : `tblastn` of `families.fa` against that genome's db, 1 HSP per subject.
  (c) pick     : per family the highest-bitscore subject wins; ties break on smaller
                 evalue, then longer alignment, then first appearance.
  (d) transcribe: slice the subject contig at the HSP span, reverse-complement when the
                 frame is negative, translate from offset 0 with table 1, drop a ragged
                 3' tail. The slice must start on the codon frame BLAST reports and the
                 gap ledger must stay non-negative, else fail closed; an HSP carrying
                 indels keeps its call row but yields no residue diff.
  (e) diff     : walk the reference slice position by position, emit one row per amino
                 acid change with its Ambler number and Omega-loop flag. Only HSPs with
                 no indel are walked, so a gap cannot shift every downstream codon.

Outputs (default `results/bla_site_novelty_de_novo/`): `shard_<k>.tsv` variant rows,
`shard_<k>.calls.tsv` one row per family call, `shard_<k>.done` sentinels, `shard_<k>.skipped.tsv` per-skipped-genome/family errors (three columns: genome_id, family_or_stage, error),
`sha256sums.txt` over the shard files. Column contract follows methods.md §4.

Environment: BLAST+ 2.17.0+ lives outside PATH on the compute host, so prepend it:
  export PATH=$HOME/tools/ncbi-blast-2.17.0+/bin:$PATH

Usage (repo root):
  .venv/bin/python scripts/42_bla_denovo_calling.py \
      --assemblies ~/bvbrc_assemblies --refs refs/bla_denovo \
      --out results/bla_site_novelty_de_novo --jobs 16 --shard-size 500
"""

import argparse
import csv
import hashlib
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

VAR_HEADER = (
    "genome_id family ambler_num ref_aa alt_aa is_omega_loop allele_id "
    "coverage identity contig contig_start contig_end strand n_hits"
).split()
CALL_HEADER = (
    "genome_id family allele_id bitscore evalue coverage identity n_hits "
    "n_variant_sites contig contig_start contig_end strand"
).split()
SKIPPED_HEADER = ["genome_id", "family_or_stage", "error"]

OMEGA_START = 164
OMEGA_END = 179

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


def log(msg):
    print(f"[42-bla-denovo] {msg}", flush=True)


def read_fasta(path):
    """Return {record_id: sequence} keyed by the first whitespace-delimited token."""
    records = {}
    name = None
    chunks = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def load_refs(refs_dir):
    """Load family metadata, allele map, and reference proteins from `refs_dir`."""
    features_path = refs_dir / "features.tsv"
    ambler_path = refs_dir / "ambler_map.tsv"
    families_path = refs_dir / "families.fa"

    for path in (features_path, ambler_path, families_path):
        if not path.exists():
            raise FileNotFoundError(f"missing reference file: {path}")

    motifs = {}
    with open(features_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, skipinitialspace=True):
            family = row["gene_family"].strip()
            motifs[family] = {
                "ref_len": int(row["ref_len"]),
                "omega_start": int(row["omega_start"]),
                "omega_end": int(row["omega_end"]),
                "offset": int(row["offset"]),
            }

    alleles = {}
    with open(ambler_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            family = row["gene_family"].strip()
            alleles[family] = {
                "allele_id": row["ref_allele"].strip(),
                "ref_len": int(row["ref_len"]),
                "offset": int(row["offset"]),
            }

    proteins = read_fasta(families_path)
    qseq_lookup = {}
    families = {}
    for qseqid, seq in proteins.items():
        if "|" not in qseqid:
            raise ValueError(f"unexpected family record id without '|': {qseqid!r}")
        family, allele_id = qseqid.split("|", 1)
        family = family.strip()
        allele_id = allele_id.strip()
        if family not in motifs:
            raise ValueError(f"{qseqid!r} names family {family!r} absent from features.tsv")
        if family not in alleles:
            raise ValueError(f"{qseqid!r} names family {family!r} absent from ambler_map.tsv")
        if motifs[family]["ref_len"] != len(seq):
            raise ValueError(
                f"family {family!r}: families.fa length {len(seq)} "
                f"!= features.tsv ref_len {motifs[family]['ref_len']}"
            )
        qseq_lookup[qseqid] = (family, allele_id)
        families[family] = {
            "allele_id": allele_id,
            "seq": seq,
            "ref_len": motifs[family]["ref_len"],
            "omega_start": motifs[family]["omega_start"],
            "omega_end": motifs[family]["omega_end"],
            "offset": motifs[family]["offset"],
        }

    order = [f for f in motifs if f in families]
    if not order:
        raise ValueError(f"no family from features.tsv found in {families_path}")
    return families, qseq_lookup, order


def db_paths(db_root, genome_id):
    base = db_root / genome_id
    prefix = str(base)
    return base, [Path(prefix + ".nin"), Path(prefix + ".nsq"), Path(prefix + ".nhr")]


def ensure_db(fna_path, genome_id, db_root, dry_run=False):
    """Build the per-genome nucleotide db when the nin/nsq/nhr trio is incomplete."""
    _base, parts = db_paths(db_root, genome_id)
    if all(p.exists() for p in parts):
        return "reuse"
    if dry_run:
        return "would build"
    base = db_root / genome_id
    base.parent.mkdir(parents=True, exist_ok=True)
    out = subprocess.run(
        [
            "makeblastdb",
            "-in",
            str(fna_path),
            "-dbtype",
            "nucl",
            "-out",
            str(base),
        ],
        capture_output=True,
        text=True,
    )
    if out.returncode != 0:
        raise RuntimeError(
            f"makeblastdb failed for {genome_id} (exit {out.returncode}): {out.stderr.strip()}"
        )
    missing = [p.name for p in parts if not p.exists()]
    if missing:
        raise RuntimeError(f"makeblastdb for {genome_id} left files missing: {missing}")
    return "built"


def run_tblastn(query_path, db_base, workdir):
    """Run tblastn for all families in one query; return parsed rows."""
    cmd = [
        "tblastn",
        "-query",
        str(query_path),
        "-db",
        str(db_base),
        "-outfmt",
        "6 qseqid sseqid pident length evalue bitscore qstart qend sstart send sframe",
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "5000",
        "-max_hsps",
        "1",
        "-num_threads",
        "1",
    ]
    out = subprocess.run(cmd, capture_output=True, text=True, cwd=str(workdir))
    if out.returncode != 0:
        raise RuntimeError(f"tblastn failed (exit {out.returncode}): {out.stderr.strip()}")

    hits = []
    for line in out.stdout.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 11:
            raise RuntimeError(f"unexpected tblastn output line: {line!r}")
        qseqid, sseqid = fields[0], fields[1]
        hits.append(
            {
                "qseqid": qseqid,
                "sseqid": sseqid,
                "pident": float(fields[2]),
                "length": int(fields[3]),
                "evalue": float(fields[4]),
                "bitscore": float(fields[5]),
                "qstart": int(fields[6]),
                "qend": int(fields[7]),
                "sstart": int(fields[8]),
                "send": int(fields[9]),
                "sframe": int(fields[10]),
            }
        )
    return hits


def best_per_family(hits, qseq_lookup):
    """Per family keep the best-bitscore subject; ties on evalue, length, first seen."""
    grouped = {}
    for hit in hits:
        if hit["qseqid"] not in qseq_lookup:
            raise RuntimeError(f"tblastn returned unknown qseqid {hit['qseqid']!r}")
        family = qseq_lookup[hit["qseqid"]][0]
        grouped.setdefault(family, []).append(hit)

    best = {}
    for family, family_hits in grouped.items():
        keyed = list(enumerate(family_hits))
        keyed.sort(
            key=lambda pair: (-pair[1]["bitscore"], pair[1]["evalue"], -pair[1]["length"], pair[0])
        )
        best[family] = keyed[0][1]
    return grouped, best


class FamilySkipped(Exception):
    """单个 family 跳过，不影响同 genome 其余 family。"""


def summarize_error(exc):
    text = f"{type(exc).__name__}: {exc}".replace("\t", " ").replace("\n", " ")
    return text[:500]


def translate(seq):
    """Translate from offset 0 with table 1; drop a trailing partial codon."""
    seq = seq.upper()
    n_codons = len(seq) // 3
    protein = []
    for idx in range(n_codons):
        codon = seq[idx * 3 : idx * 3 + 3]
        protein.append(CODON_TABLE.get(codon, "X"))
    return "".join(protein)


def read_contigs(fna_path):
    contigs = {}
    name = None
    chunks = []
    with open(fna_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    contigs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        contigs[name] = "".join(chunks)
    return contigs


def call_family(genome_id, family, spec, hit, family_hits, contigs):
    """Transcribe one HSP and diff it against the reference slice."""
    contig = contigs.get(hit["sseqid"])
    if contig is None:
        raise RuntimeError(
            f"{genome_id}/{family}: subject {hit['sseqid']!r} absent from the assembly"
        )

    if hit["sframe"] > 0:
        lo, hi = hit["sstart"], hit["send"]
        strand = "+"
    elif hit["sframe"] < 0:
        lo, hi = hit["send"], hit["sstart"]
        strand = "-"
    else:
        raise RuntimeError(f"{genome_id}/{family}: sframe == 0 in tblastn output")

    span = contig[lo - 1 : hi].upper()
    if len(span) != hi - lo + 1:
        raise RuntimeError(f"{genome_id}/{family}: contig slice {lo}-{hi} gave {len(span)} bases")
    if strand == "-":
        span = span.translate(COMPLEMENT)[::-1]

    protein = translate(span)
    ref_seq = spec["seq"]
    ref_slice = ref_seq[hit["qstart"] - 1 : hit["qend"]]
    expected = hit["qend"] - hit["qstart"] + 1
    # BLAST anchors sstart on the first base of the aligned codon in its frame, and the
    # slice is cut from offset 0 of that span, so the two offsets must agree.
    if strand == "+":
        frame_off = (lo - 1) % 3
    else:
        frame_off = (len(contig) - hi) % 3
    if frame_off != abs(hit["sframe"]) - 1:
        log(
            f"WARNING {genome_id}/{family} {hit['sseqid']} sframe={hit['sframe']} "
            f"slice_offset={frame_off}: codon frame not anchored, residues may be mis-framed"
        )

    aln_len = hit["length"]
    query_gaps = aln_len - expected
    subject_gaps = aln_len - len(protein)
    mismatch = (
        f"{genome_id}/{family}: length mismatch protein={len(protein)} "
        f"query_span={expected} reference={len(ref_slice)} alignment={aln_len} "
        f"query_gaps={query_gaps} subject_gaps={subject_gaps} "
        f"sframe={hit['sframe']} n_codons={len(span) // 3}"
    )
    if len(ref_slice) != expected or query_gaps < 0 or subject_gaps < 0:
        raise RuntimeError(mismatch)
    if abs(len(protein) - expected) > 3:
        if query_gaps > 0 or subject_gaps > 0:
            raise FamilySkipped(mismatch)
        raise RuntimeError(mismatch)

    subjects = {h["sseqid"] for h in family_hits}
    coverage = round(expected / spec["ref_len"], 4)
    identity = round(hit["pident"] / 100.0, 4)

    rows = []
    if query_gaps or subject_gaps:
        log(
            f"WARNING {genome_id}/{family} HSP {hit['sseqid']} has indels "
            f"(alignment={aln_len} query_span={expected} subject_codons={len(protein)} "
            f"query_gaps={query_gaps} subject_gaps={subject_gaps}); residue diff skipped"
        )
    else:
        for idx in range(expected):
            ref_aa = ref_slice[idx]
            alt_aa = protein[idx]
            if ref_aa == alt_aa:
                continue
            ambler_num = hit["qstart"] + idx + spec["offset"]
            rows.append(
                [
                    genome_id,
                    family,
                    ambler_num,
                    ref_aa,
                    alt_aa,
                    str(spec["omega_start"] <= ambler_num <= spec["omega_end"]),
                    spec["allele_id"],
                    f"{coverage:.4f}",
                    f"{identity:.4f}",
                    hit["sseqid"],
                    lo,
                    hi,
                    strand,
                    len(subjects),
                ]
            )

    call = [
        genome_id,
        family,
        spec["allele_id"],
        f"{hit['bitscore']:.1f}",
        f"{hit['evalue']:.3g}",
        f"{coverage:.4f}",
        f"{identity:.4f}",
        len(subjects),
        len(rows),
        hit["sseqid"],
        lo,
        hi,
        strand,
    ]
    return rows, call


def process_genome(genome_id, ctx):
    """Build/reuse this genome's db, run tblastn, return variant, call and skipped rows."""
    families = ctx["families"]
    qseq_lookup = ctx["qseq_lookup"]
    db_root = ctx["db_root"]
    query_path = ctx["query_path"]
    fna_path = ctx["assemblies"] / f"{genome_id}.fna"
    skipped_rows = []

    try:
        if not fna_path.exists():
            skipped_rows.append(["stage:assembly", "assembly fna missing"])
            log(f"{genome_id}: assembly missing, skipping")
            return genome_id, [], [], skipped_rows
        db_root.mkdir(parents=True, exist_ok=True)
    except Exception as exc:
        skipped_rows.append(["stage:assembly", summarize_error(exc)])
        log(f"{genome_id} stage:assembly: {summarize_error(exc)}")
        return genome_id, [], [], skipped_rows

    try:
        db_state = ensure_db(fna_path, genome_id, db_root)
    except Exception as exc:
        skipped_rows.append(["stage:db", summarize_error(exc)])
        log(f"{genome_id} stage:db: {summarize_error(exc)}")
        return genome_id, [], [], skipped_rows

    try:
        hits = run_tblastn(query_path, db_root / genome_id, ctx["tmp_dir"])
    except Exception as exc:
        skipped_rows.append(["stage:tblastn", summarize_error(exc)])
        log(f"{genome_id} stage:tblastn: {summarize_error(exc)}")
        return genome_id, [], [], skipped_rows
    if not hits:
        skipped_rows.append(["stage:tblastn", "zero bla hits (true negative or no coverage)"])
        log(f"{genome_id}: zero bla hits, recorded as skipped")
        return genome_id, [], [], skipped_rows

    try:
        grouped, best = best_per_family(hits, qseq_lookup)
        contigs = read_contigs(fna_path)
    except Exception as exc:
        skipped_rows.append(["stage:load", summarize_error(exc)])
        log(f"{genome_id} stage:load: {summarize_error(exc)}")
        return genome_id, [], [], skipped_rows

    variant_rows = []
    call_rows = []
    for family in ctx["family_order"]:
        hit = best.get(family)
        if hit is None:
            continue
        try:
            rows, call = call_family(
                genome_id, family, families[family], hit, grouped[family], contigs
            )
        except FamilySkipped as exc:
            skipped_rows.append([family, summarize_error(exc)])
            log(f"{genome_id} {family}: {summarize_error(exc)}")
            continue
        except Exception as exc:
            skipped_rows.append([family, summarize_error(exc)])
            log(f"{genome_id} {family}: {summarize_error(exc)}")
            continue
        variant_rows.extend(rows)
        call_rows.append(call)
    del db_state
    return genome_id, variant_rows, call_rows, skipped_rows


def write_shard(out_dir, index, variant_rows, call_rows, skipped_rows, genome_count, elapsed):
    var_path = out_dir / f"shard_{index}.tsv"
    call_path = out_dir / f"shard_{index}.calls.tsv"
    skip_path = out_dir / f"shard_{index}.skipped.tsv"
    done_path = out_dir / f"shard_{index}.done"

    for path, header, rows in (
        (var_path, VAR_HEADER, variant_rows),
        (call_path, CALL_HEADER, call_rows),
        (skip_path, SKIPPED_HEADER, skipped_rows),
    ):
        tmp = path.with_name(path.name + ".tmp")
        with open(tmp, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        os.replace(tmp, path)

    tmp = done_path.with_name(done_path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(f"shard\t{index}\n")
        fh.write(f"genomes\t{genome_count}\n")
        fh.write(f"variant_rows\t{len(variant_rows)}\n")
        fh.write(f"calls\t{len(call_rows)}\n")
        fh.write(f"skipped\t{len(skipped_rows)}\n")
        fh.write(f"elapsed_s\t{elapsed:.1f}\n")
    os.replace(tmp, done_path)


def write_sha256(out_dir):
    lines = []
    for path in sorted(out_dir.glob("shard_*")):
        if not path.is_file() or path.name.endswith(".tmp"):
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        lines.append(f"{digest}  {path.name}\n")
    target = out_dir / "sha256sums.txt"
    tmp = target.with_name(target.name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.writelines(lines)
    os.replace(tmp, target)


def main():
    parser = argparse.ArgumentParser(description="De novo bla CDS calling via tblastn.")
    parser.add_argument("--assemblies", type=Path, default=Path.home() / "bvbrc_assemblies")
    parser.add_argument("--refs", type=Path, default=REPO / "refs" / "bla_denovo")
    parser.add_argument("--out", type=Path, default=REPO / "results" / "bla_site_novelty_de_novo")
    parser.add_argument("--db", type=Path, default=None)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 8))
    parser.add_argument("--shard-size", type=int, default=500)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    if args.jobs < 1:
        raise ValueError("--jobs must be >= 1")
    if args.shard_size < 1:
        raise ValueError("--shard-size must be >= 1")

    families, qseq_lookup, family_order = load_refs(args.refs)
    query_path = args.refs / "families.fa"
    db_root = args.db if args.db is not None else args.assemblies / "bla_db" / "families"

    genome_ids = sorted(p.stem for p in args.assemblies.glob("*.fna"))
    if args.limit:
        genome_ids = genome_ids[: args.limit]
    if not genome_ids:
        log(f"no assemblies found under {args.assemblies}")
        return 1

    n_shards = (len(genome_ids) + args.shard_size - 1) // args.shard_size
    log(f"assemblies   : {args.assemblies}")
    log(f"genomes      : {len(genome_ids)}")
    log(f"shards       : {n_shards} (shard-size {args.shard_size})")
    log(f"db root      : {db_root}")
    log(f"out dir      : {args.out}")
    for family in family_order:
        spec = families[family]
        log(
            f"family {family:6s}: allele {spec['allele_id']:8s} "
            f"len {spec['ref_len']:3d} offset {spec['offset']} "
            f"omega {spec['omega_start']}-{spec['omega_end']}"
        )

    if args.dry_run:
        probe = genome_ids[:3]
        for genome_id in probe:
            fna_path = args.assemblies / f"{genome_id}.fna"
            state = "missing assembly"
            if fna_path.exists():
                state = ensure_db(fna_path, genome_id, db_root, dry_run=True)
            log(f"dry-run {genome_id}: db {state}")
        log(f"dry-run first genomes: {', '.join(genome_ids[:3])}")
        log("dry-run: nothing written")
        return 0

    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path.cwd()

    ctx = {
        "families": families,
        "qseq_lookup": qseq_lookup,
        "family_order": family_order,
        "db_root": db_root,
        "query_path": query_path,
        "assemblies": args.assemblies,
        "tmp_dir": tmp_dir,
    }

    worker = partial(process_genome, ctx=ctx)
    total_variant = 0
    total_calls = 0
    total_skipped = 0
    started = time.time()

    for index in range(n_shards):
        done_path = out_dir / f"shard_{index}.done"
        if args.resume and done_path.exists():
            log(f"shard {index}: done, skipping")
            continue
        failed_path = out_dir / f"shard_{index}.FAILED"
        if failed_path.exists():
            failed_path.unlink()

        chunk = genome_ids[index * args.shard_size : (index + 1) * args.shard_size]
        shard_start = time.time()
        log(f"shard {index}: {len(chunk)} genomes, {args.jobs} workers")
        variant_rows = []
        call_rows = []
        skipped_rows = []
        try:
            with ProcessPoolExecutor(max_workers=args.jobs) as pool:
                for genome_id, vrows, crows, srows in pool.map(worker, chunk):
                    variant_rows.extend(vrows)
                    call_rows.extend(crows)
                    skipped_rows.extend([genome_id] + row for row in srows)
        except Exception:
            import traceback

            with open(failed_path, "w", encoding="utf-8") as fh:
                fh.write(traceback.format_exc())
            log(f"shard {index}: FAILED, see {failed_path}")
            raise

        elapsed = time.time() - shard_start
        write_shard(
            out_dir, index, variant_rows, call_rows, skipped_rows, len(chunk), elapsed
        )
        total_variant += len(variant_rows)
        total_calls += len(call_rows)
        total_skipped += len(skipped_rows)
        log(
            f"shard {index}: {len(chunk)} genomes, {len(call_rows)} calls, "
            f"{len(skipped_rows)} skipped, {len(variant_rows)} variant rows, "
            f"{elapsed:.1f}s"
        )

    write_sha256(out_dir)
    log(
        f"finished in {time.time() - started:.1f}s: {len(genome_ids)} genomes, "
        f"{total_calls} calls, {total_skipped} skipped, {total_variant} variant rows"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
