#!/usr/bin/env python3
"""H2 generalization: freeze the non-bla protein set and pool ESMC-600M
embeddings to genome-level features, per drug space.

The bla channel that the B2/B3 arms use is
``results/embeddings/genome_features_esmc600m.npz`` — the mean of the ESMC-600M
embeddings of a genome's observed bla alleles (``scripts/embed_02_genome_pool.py``).
No equivalent exists for sul/dfr/aac/aph/qnr, because the allele cache
``esmc600m_allele.npz`` holds only the 354 bla alleles and
``data/processed/gene_sequences.fa`` only bla loci. This script closes that gap
with the same contract, in two stages that run on different machines:

  stage ``dedupe`` (this machine, CPU): read the per-locus protein FASTA produced
      by ``scripts/37_nonbla_amr_calls.py extract`` together with its manifest
      (which carries the per-locus ``protein_sha256``) and emit
        * ``nonbla_proteins_unique.fa`` — one record per DISTINCT protein, keyed
          by its sha256 (identical observed proteins embed once, so the GPU pass
          costs 801 sequences instead of 45,302);
        * ``locus_to_protein.tsv``  — sequence_id -> protein sha256 (exact join
          back to the inventory);
      and abort if a locus in the manifest is not in the FASTA or has a
      conflicting sha (fail-closed, never a partial map).

  stage ``pool`` (this machine, after the GPU pass): read the embed_01 cache for
      the unique proteins and build one genome-level npz per space, with the
      embed_02 contract fields (ids, embedding, sha256 of the unique FASTA,
      model, pooling), the reader fields expected by
      ``scripts/20_embed_baseline.load_feature_lookup`` (genome_ids, features)
      and space, has_space, n_proteins_used,
      n_loci_covered/uncovered and labels_sha256 of the filtered label table.
      A genome whose space loci are all missing from the cache gets a zero
      vector with has_space=1 and n_proteins_used=0 — recorded, never averaged
      over a silent subset.

GPU stage in between (win4070, repo root, the venv that has torch):
  python3 scripts/embed_01_extract_esmc600m.py \
      --fasta results/rescue_law_generalization/embeddings/nonbla_proteins_unique.fa \
      --out   results/rescue_law_generalization/embeddings/esmc600m_nonbla_protein.npz

Usage (repo root):
  .venv/bin/python scripts/39_nonbla_embeddings.py dedupe
  .venv/bin/python scripts/39_nonbla_embeddings.py pool --space sul_dfr
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
WORK = REPO / "results/rescue_law_generalization/work"
OUT_DIR = REPO / "results/rescue_law_generalization/embeddings"
DEFAULT_FASTA = WORK / "nonbla_proteins.fa"
DEFAULT_MANIFEST = WORK / "nonbla_proteins_manifest.tsv"
DEFAULT_UNIQUE_FA = OUT_DIR / "nonbla_proteins_unique.fa"
DEFAULT_LOCUS_MAP = OUT_DIR / "locus_to_protein.tsv"
DEFAULT_PROTEIN_NPZ = OUT_DIR / "esmc600m_nonbla_protein.npz"
DEFAULT_INVENTORY = REPO / "results/rescue_law_generalization/gene_inventory_nonbla.csv"
SPACE_LABELS = {"sul_dfr": "labels_sul_dfr_genome_drug.csv",
                "amg": "labels_amg_genome_drug.csv",
                "fq": "labels_fq_genome_drug.csv"}
POOLING = "mean_residue"
MODEL = "biohub/ESMC-600M"
EMBED_DIM = 1152


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_sidecar(path: Path) -> None:
    path.with_suffix(path.suffix + ".sha256").write_text(
        f"{sha256_file(path)}  {path.name}\n")


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(chunks)
            name, chunks = line[1:].split()[0], []
        elif name is not None:
            chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def dedupe(fasta: Path, manifest: Path, unique_out: Path, map_out: Path) -> dict:
    """Unique-protein FASTA + locus->protein map, cross-checked against sha."""
    seqs = read_fasta(fasta)
    man = pd.read_csv(manifest, sep="\t", dtype=str, keep_default_na=False)
    ok = man[man.status.eq("ok")].copy()
    if ok.sequence_id.duplicated().any():
        raise SystemExit("duplicate sequence_id rows in the extraction manifest")
    missing = sorted(set(ok.sequence_id) - set(seqs))
    if missing:
        raise SystemExit(f"{len(missing)} manifest loci absent from the FASTA, "
                         f"e.g. {missing[:3]}")
    extra = sorted(set(seqs) - set(ok.sequence_id))
    if extra:
        raise SystemExit(f"{len(extra)} FASTA records have no manifest row, "
                         f"e.g. {extra[:3]}")
    # independent recomputation of the sha from the sequence actually embedded
    man_sha = dict(zip(ok.sequence_id, ok.protein_sha256, strict=True))
    recomputed = {sid: hashlib.sha256(seqs[sid].encode()).hexdigest()
                  for sid in ok.sequence_id}
    mismatch = [s for s in ok.sequence_id if recomputed[s] != man_sha[s]]
    if mismatch:
        raise SystemExit(f"manifest protein_sha256 disagrees with the FASTA for "
                         f"{len(mismatch)} loci, e.g. {mismatch[:3]}")
    uniques: dict[str, str] = {}
    for sid in sorted(seqs):
        sha = recomputed[sid]
        if sha in uniques and uniques[sha] != seqs[sid]:
            raise SystemExit(f"sha collision at {sha}")
        uniques[sha] = seqs[sid]
    unique_out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(unique_out) + ".tmp")
    with open(tmp, "w") as fh:
        for sha in sorted(uniques):
            fh.write(f">{sha}\n{uniques[sha]}\n")
    tmp.replace(unique_out)
    map_tmp = Path(str(map_out) + ".tmp")
    with open(map_tmp, "w") as fh:
        fh.write("sequence_id\tprotein_sha256\taa_length\n")
        for sid in sorted(recomputed):
            fh.write(f"{sid}\t{recomputed[sid]}\t{len(seqs[sid])}\n")
    map_tmp.replace(map_out)
    write_sidecar(unique_out)
    write_sidecar(map_out)
    return {"n_loci": int(len(recomputed)), "n_unique_proteins": len(uniques),
            "aa_length_min": min(len(s) for s in uniques.values()),
            "aa_length_max": max(len(s) for s in uniques.values()),
            "aa_length_median": float(np.median([len(s) for s in uniques.values()])),
            "unique_fasta": str(unique_out),
            "unique_fasta_sha256": sha256_file(unique_out),
            "locus_map": str(map_out), "locus_map_sha256": sha256_file(map_out),
            "excluded_loci": int((~man.status.eq("ok")).sum()),
            "exclusion_reasons": man.loc[~man.status.eq("ok"), "reason"]
            .value_counts().to_dict()}


def space_genome_proteins(inventory: Path, member_spaces: set[str],
                          locus_map: pd.DataFrame, usable_shas: set[str],
                          row_spaces) -> pd.DataFrame:
    """Rows of the feature-eligible in-space inventory joined to their protein sha."""
    inv = pd.read_csv(inventory, dtype=str, keep_default_na=False)
    sel = inv[(inv.call_kind.eq("acquired_amr_protein"))
              & (inv.feature_eligible.astype(str).str.lower().eq("true"))]
    sel = sel[sel["class"].map(lambda c: bool(set(row_spaces(c)) & member_spaces))]
    joined = sel.merge(locus_map, on="sequence_id", how="left")
    joined["in_cache"] = joined.protein_sha256.isin(usable_shas)
    return joined


def load_space():
    import importlib.util

    path = REPO / "scripts/38_nonbla_space.py"
    spec = importlib.util.spec_from_file_location("amr_38_space", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def pool_space(space: str, protein_npz: Path, unique_fa: Path, inventory: Path,
               labels: Path, out_dir: Path,
               map_path: Path | None = None) -> dict:
    """Genome-level mean pooling over the space's distinct observed proteins."""
    m38 = load_space()
    with np.load(protein_npz, allow_pickle=False) as data:
        ids = data["ids"].astype(str).tolist()
        emb = data["embedding"].astype(np.float32)
        cache_sha = str(data["sha256"])
        cache_model = str(data.get("model", ""))
        cache_pooling = str(data.get("pooling", ""))
    if cache_sha != sha256_file(unique_fa):
        raise SystemExit(f"stale protein cache: npz sha256 {cache_sha[:12]} != "
                         f"{sha256_file(unique_fa)[:12]} of {unique_fa}")
    if len(set(ids)) != len(ids) or emb.shape != (len(ids), EMBED_DIM):
        raise SystemExit("protein cache id/embedding shape problem")
    if not np.isfinite(emb).all():
        raise SystemExit("non-finite values in the protein cache")
    lookup = dict(zip(ids, range(len(ids)), strict=True))

    locus_map = pd.read_csv(map_path or DEFAULT_LOCUS_MAP, sep="\t", dtype=str,
                            keep_default_na=False)
    rows = space_genome_proteins(inventory, m38.SPACE_MEMBERS[space], locus_map,
                                 set(ids), m38.row_spaces)
    labels_df = pd.read_csv(labels, dtype=str, keep_default_na=False)
    genomes = sorted(set(labels_df.genome_id))
    emb_space = np.zeros((len(genomes), emb.shape[1]), dtype=np.float32)
    has_space = np.zeros(len(genomes), dtype=np.int8)
    n_used = np.zeros(len(genomes), dtype=np.int32)
    n_loci = np.zeros(len(genomes), dtype=np.int32)
    n_uncovered = np.zeros(len(genomes), dtype=np.int32)
    pos = {g: i for i, g in enumerate(genomes)}
    covered = rows[rows.in_cache & rows.genome_id.isin(set(genomes))]
    uncovered = rows[(~rows.in_cache) & rows.genome_id.isin(set(genomes))]
    for gid, grp in covered.groupby("genome_id", sort=True):
        i = pos[gid]
        shas = sorted(set(grp.protein_sha256))
        idx = np.array([lookup[s] for s in shas])
        emb_space[i] = emb[idx].mean(axis=0)
        has_space[i] = 1
        n_used[i] = len(shas)
        n_loci[i] = int(len(grp))
    for gid, grp in uncovered.groupby("genome_id", sort=True):
        i = pos[gid]
        has_space[i] = 1
        n_uncovered[i] = int(len(grp))
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"genome_features_nonbla_{space}_esmc600m.npz"
    tmp = Path(str(out) + ".tmp")
    with open(tmp, "wb") as fh:
        # ids/embedding follow embed_02; genome_ids/features follow the reader
        # contract of scripts/20_embed_baseline.load_feature_lookup.
        np.savez(fh, ids=np.asarray(genomes, dtype=np.str_), embedding=emb_space,
                 genome_ids=np.asarray(genomes, dtype=np.str_), features=emb_space,
                 has_space=has_space, n_proteins_used=n_used, n_loci_covered=n_loci,
                 n_loci_uncovered=n_uncovered,
                 sha256=np.str_(cache_sha), model=np.str_(cache_model),
                 pooling=np.str_(cache_pooling), space=np.str_(space),
                 labels_sha256=np.str_(sha256_file(labels)),
                 protein_npz_sha256=np.str_(sha256_file(protein_npz)))
    tmp.replace(out)
    write_sidecar(out)
    return {"space": space, "n_genomes": len(genomes),
            "n_genomes_with_space_protein": int((n_used > 0).sum()),
            "n_genomes_zero_vector": int((has_space == 0).sum()),
            "n_loci_uncovered_total": int(n_uncovered.sum()),
            "mean_proteins_per_carrier": float(
                n_used[n_used > 0].mean()) if (n_used > 0).any() else 0.0,
            "out": str(out), "out_sha256": sha256_file(out),
            "labels_sha256": sha256_file(labels),
            "cache_model": cache_model, "cache_pooling": cache_pooling}


def self_check() -> int:
    """Pure-logic checks on synthetic files in a temp dir; no repo artifact read."""
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        fasta = root / "loci.fa"
        fasta.write_text(
            ">g1|c1|10|25|sul1\nMKFGQ\n"
            ">g1|c2|30|45|sul1\nMKFGQ\n"
            ">g2|c1|5|20|dfrA14\nMQKDE\n"
            ">g3|c1|1|16|sul2\nAAAA\n")
        sha = lambda s: hashlib.sha256(s.encode()).hexdigest()  # noqa: E731
        man = root / "manifest.tsv"
        rows = [("MKFGQ", "g1|c1|10|25|sul1"), ("MKFGQ", "g1|c2|30|45|sul1"),
                ("MQKDE", "g2|c1|5|20|dfrA14"), ("AAAA", "g3|c1|1|16|sul2")]
        with open(man, "w") as fh:
            fh.write("sequence_id\tprotein_sha256\tstatus\treason\n")
            for prot, sid in rows:
                fh.write(f"{sid}\t{sha(prot)}\tok\t\n")
            fh.write("g4|c1|1|16|sul3\t\texcluded\tinternal_stop\n")
        uniq = root / "unique.fa"
        lmap = root / "locus_map.tsv"
        stats = dedupe(fasta, man, uniq, lmap)
        assert stats["n_loci"] == 4 and stats["n_unique_proteins"] == 3, stats
        assert stats["excluded_loci"] == 1, stats
        assert stats["exclusion_reasons"] == {"internal_stop": 1}, stats
        assert stats["aa_length_min"] == 4 and stats["aa_length_max"] == 5, stats
        assert uniq.is_file() and lmap.is_file()
        assert Path(str(uniq) + ".sha256").is_file()

        # a manifest sha that disagrees with the FASTA aborts, never half-maps
        bad_man = root / "bad_manifest.tsv"
        bad_man.write_text(man.read_text().replace(sha("AAAA"), "0" * 64, 1))
        try:
            dedupe(fasta, bad_man, root / "u2.fa", root / "m2.tsv")
        except SystemExit as exc:
            assert "disagrees" in str(exc), str(exc)
        else:
            raise AssertionError("dedupe accepted a sha mismatch")
        # a locus in the manifest but not in the FASTA aborts too
        drop = root / "drop.tsv"
        drop.write_text("\n".join(man.read_text().splitlines()[:-2]) + "\n")
        try:
            dedupe(fasta, drop, root / "u3.fa", root / "m3.tsv")
        except SystemExit:
            pass  # FASTA has more records than the manifest -> extra-records abort
        else:
            raise AssertionError("dedupe accepted a truncated manifest")

        # pooling: fake protein cache + inventory + labels, exact mean contract
        inv = root / "inv.csv"
        with open(inv, "w") as fh:
            fh.write("genome_id,call_kind,class,gene_symbol,sequence_id,"
                     "feature_eligible\n")
            for gid, sym, clazz, sid in [
                    ("g1", "sul1", "SULFONAMIDE", "g1|c1|10|25|sul1"),
                    ("g1", "sul1", "SULFONAMIDE", "g1|c2|30|45|sul1"),
                    ("g2", "dfrA14", "TRIMETHOPRIM", "g2|c1|5|20|dfrA14"),
                    ("g3", "sul2", "SULFONAMIDE", "g3|c1|1|16|sul2"),
                    ("g4", "mph(A)", "MACROLIDE", "g4|c1|1|16|mphA"),
                    ("g1", "sul3", "SULFONAMIDE", "g1|c3|1|16|sul3")]:
                fh.write(f"{gid},acquired_amr_protein,{clazz},{sym},{sid},true\n")
        labels = root / "labels.csv"
        labels.write_text("genome_id,species,drug,sir,collection_year,families,"
                          "holdout_reason,n_records,n_resolved,testing_standards\n"
                          "g1,Escherichia coli,trimethoprim/sulfamethoxazole,R,2010,"
                          "sul1,,1,1,CLSI\n")
        map_df = pd.read_csv(lmap, sep="\t", dtype=str, keep_default_na=False)
        shas = sorted(set(map_df.protein_sha256))
        table = {s: np.full(EMBED_DIM, i + 1.0, np.float32) for i, s in enumerate(shas)}
        npz = root / "proteins.npz"
        np.savez(npz, ids=np.asarray(shas, dtype=np.str_),
                 embedding=np.stack([table[s] for s in shas]),
                 sha256=np.str_(sha256_file(uniq)), model=np.str_(MODEL),
                 pooling=np.str_(POOLING))
        out = root / "pool"
        info = pool_space("sul_dfr", npz, uniq, inv, labels, out, map_path=lmap)
        assert info["n_genomes"] == 1, info
        got = np.load(info["out"])
        # g1 carries sul1 twice (one distinct protein) -> that protein's vector
        assert np.allclose(got["embedding"][0], table[sha("MKFGQ")]), "pool not mean of distinct"
        # dual read contract: 20_embed_baseline.load_feature_lookup keys
        assert list(got["genome_ids"].astype(str)) == list(got["ids"].astype(str))
        assert np.array_equal(got["features"], got["embedding"])
        assert int(got["n_proteins_used"][0]) == 1 and int(got["has_space"][0]) == 1
        # g1's ineligible-by-absence sul3 locus is simply not in the map: recorded
        assert int(got["n_loci_uncovered"][0]) == 1, got["n_loci_uncovered"]

        stale = root / "stale.npz"
        np.savez(stale, ids=np.asarray(shas, dtype=np.str_),
                 embedding=np.stack([table[s] for s in shas]),
                 sha256=np.str_("0" * 64), model=np.str_(MODEL),
                 pooling=np.str_(POOLING))
        try:
            pool_space("sul_dfr", stale, uniq, inv, labels, root / "pool2",
                       map_path=lmap)
        except SystemExit as exc:
            assert "stale protein cache" in str(exc), str(exc)
        else:
            raise AssertionError("pool accepted a stale cache")
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--self-check" in argv:  # harness convention (tests/test_era_matched.py)
        return self_check()
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=["dedupe", "pool"])
    ap.add_argument("--fasta", type=Path, default=DEFAULT_FASTA)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--unique-out", type=Path, default=DEFAULT_UNIQUE_FA)
    ap.add_argument("--locus-map", type=Path, default=DEFAULT_LOCUS_MAP)
    ap.add_argument("--protein-npz", type=Path, default=DEFAULT_PROTEIN_NPZ)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--labels", type=Path, default=None,
                    help="label table whose genomes define the pooling universe "
                         "(default: results/rescue_law_generalization/<space> table)")
    ap.add_argument("--space", default="sul_dfr", choices=list(SPACE_LABELS))
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args(argv)

    if args.stage == "dedupe":
        stats = dedupe(args.fasta, args.manifest, args.unique_out, args.locus_map)
        (args.out_dir / "dedupe_summary.json").write_text(
            json.dumps(stats, indent=2) + "\n")
        print(json.dumps(stats, indent=2))
        return 0

    labels = args.labels or (REPO / "results/rescue_law_generalization"
                             / SPACE_LABELS[args.space])
    stats = pool_space(args.space, args.protein_npz, args.unique_out, args.inventory,
                       labels, args.out_dir, map_path=args.locus_map)
    (args.out_dir / f"pool_summary_{args.space}.json").write_text(
        json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
