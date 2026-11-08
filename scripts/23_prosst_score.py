#!/usr/bin/env python3
"""Stage-5: ProSST-2048 zero-shot scoring over the KPC clinical panel (4th scorer).

Official chain (ai4protein/ProSST, NeurIPS 2024):
  PDB -> structure quantizer (GVP graph encoder ``AE.pt`` + ``2048.joblib``
  k-means head, i.e. the released ``SSTPredictor`` wiring) -> discrete
  structure tokens -> ProSST-2048 joint scoring (``ss_input_ids`` wrapped as
  ``[1, tok+3..., 2]`` exactly like ``zero_shot/proteingym_benchmark.py``)
  -> masked-marginal ΔLLR with the zs_01 convention (mutant position masked,
  logP(mut) − logP(wt), batched forward on CPU, per-position on MPS).

Why NOT Foldseek 3Di: the released ``AI4Protein/ProSST-2048`` weights were
trained on the GVP quantizer vocabulary (paper Table 3 ablation "ProSST
(Foldseek)" is a separate training run, shipped as ``AI4Protein/ProSST-
Foldseek`` on HF). Feeding 20-letter 3Di strings into ProSST-2048's 2051-entry
structure embedding is undefined, so the planned foldseek wiring was replaced
with the official GVP quantizer. ``foldseek`` is still reported by ``--check``
for provenance but is NOT required for this chain.

LM head tying (erratum 2026-11-02): the released ``AI4Protein/ProSST-2048``
checkpoint ships 275 tensors but NOT ``cls.predictions.decoder.weight``, and
its config carries no ``tie_word_embeddings`` flag, so ``from_pretrained``
initialises that head randomly on every load (``initializer_range`` normal).
The vendor modelling code lists the decoder in ``_tied_weights_keys`` and says
"the output weights are the same as the input embeddings", so an untied load
turns every masked-LM log-prob into a draw from a random matrix — two loads of
the same weights moved one logP by 1.39 nat and two panel-scale runs disagreed
on allele ΔLLR by up to 2.21 (results/zs_rescue_prosst/zs_rescue_prosst.md
§3.1). ``ProSSTScorer`` therefore ties the decoder to the input embeddings
after loading and verifies the tie element-wise (fail-closed); pass
``--allow-untied-head`` only to reproduce that legacy defect for the erratum
evidence. Products written after the fix must say so (``--out-suffix`` +
provenance ``lm_head`` block) and never overwrite a pre-fix file.

This is version-dependent, not model-dependent: transformers <5 applies the
declared tie inside ``from_pretrained`` (the decoder is then the *same tensor
object* as the input embeddings, so it never appears in ``named_parameters()``),
while transformers 5.x leaves it a separate random tensor. ``ProSSTScorer``
handles both — it ties when there is a head to tie (``lm_head=tied``) and only
verifies object identity/equality when the loader already tied it
(``lm_head=tied_by_loader``); both give the same head sha256
``42146fdf97935198…``. The pre-fix artifacts were produced under 5.x (see the
``cls.predictions.decoder.weight | MISSING |`` load report in
``logs/prosst_20261016_m4.log``), which is why they are not reproducible.

Outputs:
  results/prosst_kpc_panel/3di_cache/<variant>.json   quantizer tokens (cached;
      name kept from the stage-5 plan; contents are GVP tokens, see "quantizer"
      field; the payload pins the quantized PDB's sha256 — a re-folded PDB is
      a cache miss, and --force re-quantizes unconditionally)
  results/prosst_kpc_panel/scores.csv                 variant, prosst_score,
      n_tokens, structure_source, status
  results/g3b_kpc2/prosst-2048__kpc2_full_scan.csv    KPC-2 full scan in the
      zs_01 schema so zs_02 --task g3b recomputes AUROC for all four scorers
      with the identical gold-standard口径 (data/raw/kpc2 gold, seed 20261015)
  ``--out-suffix S`` writes ``scores{S}.csv`` / ``prosst-2048__kpc2_full_scan
  {S}.csv`` + ``provenance{S}.json`` instead (used by the untied-head erratum;
  an existing file is never overwritten unless ``--allow-overwrite``)

Usage:
  python scripts/23_prosst_score.py --check
  python scripts/23_prosst_score.py --self-check-head    # tied vs untied loads
  python scripts/23_prosst_score.py --limit 5            # panel smoke
  python scripts/23_prosst_score.py                      # full panel
  python scripts/23_prosst_score.py --scan-kpc2          # DE full scan (G3b)
  python scripts/23_prosst_score.py --scan-kpc2 --out-suffix _tied   # erratum
"""
from __future__ import annotations

import argparse
import csv
import difflib
import hashlib
import json
import pickle
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
STRUCTURES_DEFAULT = REPO / "results" / "structures_kpc_panel"
MODEL_ID = "AI4Protein/ProSST-2048"
OUT_DIR = REPO / "results" / "prosst_kpc_panel"
CACHE_DIR = OUT_DIR / "3di_cache"
G3B_DIR = REPO / "results" / "g3b_kpc2"
PANEL_SUMMARY = STRUCTURES_DEFAULT / "summary.csv"
REF_FASTA = REPO / "data" / "processed" / "allele_seqs.fa"
REF_SEQ_ID = "KPC-2"
KPC_WT_FASTA = REPO / "data" / "raw" / "kpc2" / "kpc2_wt.fasta"
PROSST_CODE_ROOT = REPO / "third_party" / "ProSST"
AA20 = list("ACDEFGHIKLMNPQRSTVWY")
WT_BASELINE_VARIANT = "KPC-2"
SCAN_MODEL_NAME = "prosst-2048"
FOLDSEEK_NOTE = (
    "not_required_for_prosst_2048 (official chain uses the GVP quantizer; "
    "foldseek 3Di belongs to the separate AI4Protein/ProSST-Foldseek model)"
)

# ProSST tokenizer special ids (vocab.txt: pad=0 cls=1 eos=2 A..Y=3..22 unk=23 mask=24)
CLS_ID, EOS_ID, MASK_ID = 1, 2, 24
# max masked positions per forward. ProSST-2048 at L=293 (KPC-2) is compute
# bound, so batching buys only GEMM efficiency: measured bitwise-identical
# scores at 4/19 positions 0.47->0.41 s and 2.24->1.79 s on CPU, while on MPS a
# multi-row batch is 10-20% SLOWER than single rows (per-sample attention bias
# tensors dominate). Hence the device-dependent batch size below.
FORWARD_BATCH = 32
SS_WRAP_CLS, SS_WRAP_EOS, SS_TOKEN_OFFSET = 1, 2, 3

# LM-head tying (see module docstring) and the erratum it caused
LM_HEAD_DECODER_SUFFIX = "cls.predictions.decoder.weight"
LM_HEAD_EMBEDDINGS_SUFFIX = "word_embeddings.weight"
LM_HEAD_DECODER_MODULE_SUFFIX = "cls.predictions.decoder"
LM_HEAD_EMBEDDINGS_MODULE_SUFFIX = "word_embeddings"
UNTIED_HEAD_DEFECT = (
    "checkpoint omits cls.predictions.decoder.weight and config sets no "
    "tie_word_embeddings, so from_pretrained initialises it randomly; vendor "
    "code intends it tied to word_embeddings (_tied_weights_keys)"
)
LOADER_TIED_HEAD_NOTE = (
    "this transformers release applies ProSSTForMaskedLM._tied_weights_keys "
    "during from_pretrained, so the decoder IS the input-embedding tensor "
    "(identity verified before scoring) and no copy was needed"
)
#: head states that may be scored on; anything else stops the run
TIED_HEAD_STATUSES = ("tied", "tied_by_loader")
ERRATUM_ID = "prosst_untied_head_2026-11-02"

# GVP quantizer hyper-parameters, copied verbatim from
# prosst/structure/get_sst_seq.py SSTPredictor.__init__ defaults
GVP_NODE_IN_DIM = (20, 3)
GVP_NODE_H_DIM = (256, 32)
GVP_EDGE_IN_DIM = (32, 1)
GVP_EDGE_H_DIM = (64, 2)
GVP_NUM_LAYERS = 6
QUANTIZER_MAX_DISTANCE = 10
QUANTIZER_MAX_BATCH_NODES = 10_000
QUANTIZER_NAME = "prosst_gvp_ae+2048.kmeans"


# ---------------------------------------------------------------------------
# tiny helpers (pure stdlib - CI-safe)
# ---------------------------------------------------------------------------


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _pkg_version(name: str) -> str:
    """Installed version of a heavy dependency, without importing it."""
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version(name)
    except PackageNotFoundError:
        return "absent"


def read_fasta_records(path: Path) -> dict[str, str]:
    """Minimal FASTA reader -> {first_token_of_header: sequence}."""
    records: dict[str, str] = {}
    name: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError(f"{path}: sequence before header")
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts).upper()
    return records


def read_fasta_record(path: Path, seq_id: str) -> str:
    records = read_fasta_records(path)
    if seq_id not in records:
        raise KeyError(f"{seq_id} not found in {path}")
    return records[seq_id]


def load_kpc2_wt(path: Path | None = None) -> str:
    records = read_fasta_records(Path(path) if path is not None else KPC_WT_FASTA)
    seq = records.get("KPC-2") or next(iter(records.values()))
    if len(seq) != 293 or seq[177] != "D":
        raise SystemExit(
            f"KPC-2 WT sanity failed: L={len(seq)} "
            f"pos178={seq[177] if len(seq) >= 178 else '?'}"
        )
    return seq


def write_csv_atomic(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    tmp.rename(path)


# ---------------------------------------------------------------------------
# mutations: ref <-> construct diff with WT-residue assertions
# ---------------------------------------------------------------------------


def mutations_from_alignment(
    ref: str, construct: str, *, variant: str = "?", expect_n_variants: int | None = None
) -> list[dict]:
    """Diff WT reference vs construct; return substitution records.

    Each record: ref_pos (1-based), construct_pos (1-based), wt_aa, mut_aa.
    Indel blocks (unequal replace / insert / delete opcodes) contribute no
    substitution. WT-residue assertions:
      * every paired position differs (wt != mut)
      * all residues are standard AA20
      * when the construct length equals the reference length, the number of
        paired substitutions must equal ``n_variants`` from summary.csv
    """
    if not ref or not construct:
        raise ValueError(f"{variant}: empty sequence")
    for seq, label in ((ref, "ref"), (construct, "construct")):
        bad = sorted(set(seq) - set(AA20))
        if bad:
            raise ValueError(f"{variant}: non-standard AA in {label}: {bad}")

    matcher = difflib.SequenceMatcher(None, ref, construct, autojunk=False)
    subs: list[dict] = []
    indel_events = 0
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        if tag == "replace":
            paired = min(i2 - i1, j2 - j1)
            for k in range(paired):
                wt_aa, mut_aa = ref[i1 + k], construct[j1 + k]
                if wt_aa == mut_aa:
                    raise ValueError(
                        f"{variant}: diff pairing claims substitution at "
                        f"ref {i1 + k + 1} but residues are equal ({wt_aa})"
                    )
                subs.append(
                    {
                        "ref_pos": i1 + k + 1,
                        "construct_pos": j1 + k + 1,
                        "wt_aa": wt_aa,
                        "mut_aa": mut_aa,
                    }
                )
            if (i2 - i1) != (j2 - j1):
                indel_events += 1
        elif tag == "insert":
            indel_events += 1
        elif tag == "delete":
            indel_events += 1

    if len(ref) == len(construct) and expect_n_variants is not None:
        if len(subs) != expect_n_variants:
            raise ValueError(
                f"{variant}: {len(subs)} substitutions parsed but summary "
                f"n_variants={expect_n_variants} (equal-length constructs)"
            )
    if not subs and indel_events == 0:
        if expect_n_variants not in (None, 0):
            raise ValueError(
                f"{variant}: no mutations parsed but n_variants={expect_n_variants}"
            )
    return subs


def tokenize_structure_sequence(tokens: list[int]) -> list[int]:
    """Official wrap: [1, tok+3 ..., 2] (proteingym_benchmark.py)."""
    return [SS_WRAP_CLS, *[t + SS_TOKEN_OFFSET for t in tokens], SS_WRAP_EOS]


def lm_head_tie_plan(params: dict) -> dict:
    """Locate the MLM decoder + input-embedding tensors in a named-parameter map.

    Pure (no torch) so the fail-closed guards are testable in the CI layer.
    ``params`` maps parameter name -> tensor (anything with a ``.shape``).
    """
    dec_key = next((k for k in params if k.endswith(LM_HEAD_DECODER_SUFFIX)), None)
    emb_key = next((k for k in params if k.endswith(LM_HEAD_EMBEDDINGS_SUFFIX)), None)
    if dec_key is None or emb_key is None:
        raise SystemExit(
            "cannot locate MLM head / input embeddings for tying "
            f"(decoder={dec_key}, embeddings={emb_key})"
        )
    dec_shape = tuple(params[dec_key].shape)
    emb_shape = tuple(params[emb_key].shape)
    if dec_shape != emb_shape:
        raise SystemExit(
            f"cannot tie MLM head: decoder {dec_shape} != word_embeddings {emb_shape}"
        )
    return {"decoder_key": dec_key, "embeddings_key": emb_key,
            "decoder_shape": list(dec_shape)}


def sha256_tensor(tensor) -> str:
    """sha256 over the float32 bytes of a parameter (provenance fingerprint)."""
    h = hashlib.sha256()
    h.update(tensor.detach().float().cpu().numpy().tobytes())
    return h.hexdigest()


def untied_head_is_random(model, torch_mod=None) -> bool:
    """True when the decoder still looks freshly initialised (not tied)."""
    torch = torch_mod if torch_mod is not None else _load_torch()[0]
    params = dict(model.named_parameters())
    plan = lm_head_tie_plan(params)
    return not torch.equal(params[plan["decoder_key"]], params[plan["embeddings_key"]])


def loader_tied_head_report(model, torch_mod) -> dict:
    """Verify a head that the loader already tied, instead of copying anything.

    transformers <5 applies ``_tied_weights_keys`` inside ``from_pretrained``, so
    the decoder holds the *same* tensor object as the input embeddings and never
    appears as a separate entry in ``named_parameters()`` — ``lm_head_tie_plan``
    therefore finds no decoder to tie. There is nothing to copy, but the head is
    still proven (object identity, else element-wise equality) before any score
    is trusted, with the same fail-closed behaviour as ``tie_lm_head``.
    """
    head = None
    emb = None
    for name, module in model.named_modules():
        weight = getattr(module, "weight", None)
        if weight is None:
            continue
        if name.endswith(LM_HEAD_DECODER_MODULE_SUFFIX):
            head = (name, weight)
        elif name.endswith(LM_HEAD_EMBEDDINGS_MODULE_SUFFIX):
            emb = (name, weight)
    if head is None or emb is None:
        raise SystemExit(
            "cannot verify the MLM head: decoder or input-embedding module "
            f"not found (decoder={head is not None}, embeddings={emb is not None})"
        )
    dec_name, dec = head
    emb_name, emb_w = emb
    if tuple(dec.shape) != tuple(emb_w.shape):
        raise SystemExit(
            f"MLM head is not tied: decoder {tuple(dec.shape)} "
            f"!= word_embeddings {tuple(emb_w.shape)}"
        )
    if dec is not emb_w and not torch_mod.equal(dec, emb_w):
        raise SystemExit(
            "MLM head is a separate untied tensor and this loader did not apply "
            "the declared tie — refusing to score a random decoder"
        )
    return {
        "status": "tied_by_loader",
        "decoder_key": f"{dec_name}.weight",
        "embeddings_key": f"{emb_name}.weight",
        "decoder_shape": list(tuple(dec.shape)),
        "weight_sha256": sha256_tensor(dec),
        "reason": LOADER_TIED_HEAD_NOTE,
    }


def _scored_head_report(model, torch_mod, *, tie_head: bool = True) -> dict:
    """Tie by default; with tie_head=False describe (and require) the legacy head."""
    params = dict(model.named_parameters())
    try:
        plan = lm_head_tie_plan(params)
    except SystemExit as exc:
        # No separate decoder parameter in named_parameters(): transformers<5
        # already tied it at load. Verify that tie rather than refusing to score.
        if "decoder=None" not in str(exc):
            raise
        if not tie_head:
            raise SystemExit(
                "--allow-untied-head asked for the legacy (random) decoder but "
                "this loader ties the head at load — nothing to reproduce, "
                "refusing to score"
            ) from exc
        return loader_tied_head_report(model, torch_mod)
    if tie_head:
        return tie_lm_head(model, torch_mod=torch_mod)
    if untied_head_is_random(model, torch_mod=torch_mod):
        return {
            "status": "untied_legacy",
            "decoder_key": plan["decoder_key"],
            "embeddings_key": plan["embeddings_key"],
            "decoder_shape": plan["decoder_shape"],
            "weight_sha256": sha256_tensor(params[plan["decoder_key"]]),
            "reason": UNTIED_HEAD_DEFECT,
        }
    raise SystemExit(
        "--allow-untied-head asked for the legacy (random) decoder but the "
        "head is already tied — nothing to reproduce, refusing to score"
    )


def tie_lm_head(model, torch_mod=None) -> dict:
    """Point the MLM decoder at the checkpoint's input embeddings. Fail-closed.

    Ported from ``scripts/zs_12_prosst_allele_scores.py`` (agent-258, 2026-11-02):
    ``AI4Protein/ProSST-2048`` ships 275 tensors but NOT
    ``cls.predictions.decoder.weight`` and its config carries no
    ``tie_word_embeddings``, so ``from_pretrained`` leaves that head randomly
    initialised on every load — every masked-LM log-prob becomes a draw from a
    random matrix (two loads moved one logP by 1.39 nat; two full panel-scale
    runs disagreed on allele ΔLLR by up to 2.21). The vendor modelling code
    intends the head tied (``_tied_weights_keys``), so tying restores
    bit-reproducibility. Raises ``SystemExit`` unless the tie is verified
    element-wise after the copy.
    """
    torch = torch_mod if torch_mod is not None else _load_torch()[0]
    params = dict(model.named_parameters())
    plan = lm_head_tie_plan(params)
    dec, emb = params[plan["decoder_key"]], params[plan["embeddings_key"]]
    before = sha256_tensor(dec)
    with torch.no_grad():
        dec.copy_(emb.detach().to(device=dec.device, dtype=dec.dtype))
    live = dict(model.named_parameters())[plan["decoder_key"]]
    if not torch.equal(live, emb):
        raise SystemExit(
            "LM head tie was requested but the decoder is not the input "
            "embeddings — refusing to score an untied head"
        )
    return {
        "status": "tied",
        "decoder_key": plan["decoder_key"],
        "embeddings_key": plan["embeddings_key"],
        "decoder_shape": plan["decoder_shape"],
        "weight_sha256": sha256_tensor(live),
        "untied_weight_sha256": before,
        "reason": UNTIED_HEAD_DEFECT,
    }


# ---------------------------------------------------------------------------
# lazy heavy deps: torch / transformers / prosst quantizer
# ---------------------------------------------------------------------------

_TORCH: dict = {}


def _load_torch():
    if "torch" not in _TORCH:
        import torch
        import torch.nn.functional as F

        _TORCH["torch"] = torch
        _TORCH["F"] = F
    return _TORCH["torch"], _TORCH["F"]


def _lazy_no_grad(fn):
    import functools

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        torch, _ = _load_torch()
        with torch.no_grad():
            return fn(*args, **kwargs)

    return wrapper


def _install_torch_scatter_shim() -> None:
    """Provide scatter_mean/sum/max without the compiled torch_scatter wheel.

    Only the scatter_mean(src, index, dim=0) call pattern used by the ProSST
    quantizer is exercised; implemented with index_add_ so results match
    torch_scatter's mean pooling.
    """
    try:
        import torch_scatter  # noqa: F401

        return
    except Exception:  # noqa: BLE001 - fall through to shim
        pass
    import types

    torch, _ = _load_torch()

    def _scatter_reduce(src, index, reduce: str, dim_size: int):
        out = torch.zeros(
            dim_size, *src.shape[1:], dtype=src.dtype, device=src.device
        )
        if reduce == "sum":
            out.index_add_(0, index, src)
            return out
        summed = out.index_add(0, index, src)
        ones = torch.zeros(dim_size, dtype=src.dtype, device=src.device)
        ones.index_add_(0, index, torch.ones_like(index, dtype=src.dtype))
        denom = ones.clamp(min=1).view(-1, *([1] * (src.dim() - 1)))
        if reduce == "mean":
            return summed / denom
        raise NotImplementedError(reduce)

    def _make(reduce: str):
        def fn(src, index, dim: int = 0, dim_size=None):
            if dim != 0:
                raise NotImplementedError("torch_scatter shim supports dim=0 only")
            if dim_size is None:
                dim_size = int(index.max()) + 1 if index.numel() else 0
            return _scatter_reduce(src, index, reduce, dim_size)

        return fn

    module = types.ModuleType("torch_scatter")
    module.scatter_sum = _make("sum")
    module.scatter_add = _make("sum")  # alias used by ProSST layer.py
    module.scatter_mean = _make("mean")
    module.scatter_max = _make("max")  # unused by the quantizer path
    sys.modules["torch_scatter"] = module


def _install_torch_geometric_shim() -> None:
    """Register a minimal torch_geometric.data (Data/Batch) if PyG is absent.

    The ProSST modules import ``torch_geometric.data`` at module top level, so
    the placeholder must exist before any ``prosst.*`` import. With the real
    package installed this is a no-op.
    """
    try:
        import torch_geometric  # noqa: F401

        return
    except Exception:  # noqa: BLE001 - fall through to shim
        pass
    import types as _types

    pkg = _types.ModuleType("torch_geometric")
    data_mod = _types.ModuleType("torch_geometric.data")
    data_mod.Data = _MiniData
    data_mod.Batch = _MiniBatch
    pkg.data = data_mod
    sys.modules["torch_geometric"] = pkg
    sys.modules["torch_geometric.data"] = data_mod


def _ensure_prosst_on_path(root: Path | None = None) -> Path:
    root = Path(root or PROSST_CODE_ROOT)
    if not (root / "prosst" / "structure").is_dir():
        raise FileNotFoundError(
            f"ProSST code not found at {root} - clone with: "
            f"git clone https://github.com/ai4protein/ProSST.git {root}"
        )
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    return root


class ProSSTQuantizer:
    """Official SSTPredictor wiring (GVP AE + k-means) without pathos/PyG deps.

    Reuses prosst.structure.build_graph / build_subgraph / encoder.gvp
    verbatim; batching is done per protein via torch_geometric Batch (real
    package if installed, else the vendored mini-Batch shim).
    """

    def __init__(self, code_root: Path | None = None, device: str = "cpu"):
        torch, _ = _load_torch()
        _install_torch_scatter_shim()
        _install_torch_geometric_shim()
        root = _ensure_prosst_on_path(code_root)
        self.torch = torch
        self.device = torch.device(device)
        self.code_root = root
        static = root / "prosst" / "structure" / "static"
        try:
            state = torch.load(static / "AE.pt", map_location="cpu", weights_only=True)
        except TypeError:  # older torch without weights_only kwarg
            state = torch.load(static / "AE.pt", map_location="cpu")
        except pickle.UnpicklingError:
            # weights_only=True refuses a checkpoint whose globals are outside its
            # allowlist; that refusal is the only sanctioned downgrade (upstream
            # state_dict is trusted repo code). Corruption or a torch-version
            # mismatch must surface instead of being retried as an unsafe load.
            state = torch.load(static / "AE.pt", map_location="cpu", weights_only=False)

        from prosst.structure.encoder.gvp import AutoGraphEncoder

        model = AutoGraphEncoder(
            node_in_dim=GVP_NODE_IN_DIM,
            node_h_dim=GVP_NODE_H_DIM,
            edge_in_dim=GVP_EDGE_IN_DIM,
            edge_h_dim=GVP_EDGE_H_DIM,
            num_layers=GVP_NUM_LAYERS,
        )
        model.load_state_dict(state)
        model.eval()
        model.to(self.device)
        self.model = model

        import joblib

        cluster = joblib.load(static / "2048.joblib")
        # sklearn>=1.3 Cython wants float32 buffers; the 1.2.2-era pickle may
        # carry float64 centers — cast in place, semantics unchanged.
        centers = getattr(cluster, "cluster_centers_", None)
        if centers is not None and centers.dtype != "float32":
            cluster.cluster_centers_ = centers.astype("float32")
        self.cluster = cluster

    def quantize(self, pdb_path: Path) -> tuple[str, list[int]]:
        """PDB -> (protein sequence, structure tokens); tokens == len(sequence)."""
        torch, F = _load_torch()
        from prosst.structure.build_graph import generate_graph
        from prosst.structure.build_subgraph import generate_pos_subgraph
        from prosst.structure.utils.data_utils import convert_graph

        graph = generate_graph(str(pdb_path), QUANTIZER_MAX_DISTANCE)
        anchors = list(range(len(graph.aa_seq)))
        subgraph_dict = generate_pos_subgraph(
            graph,
            None,
            QUANTIZER_MAX_DISTANCE,
            anchor_nodes=anchors,
            verbose=False,
            pure_subgraph=True,
        )
        subgraphs = [convert_graph(subgraph_dict[a]) for a in anchors]

        tokens: list[int] = []
        batch_cls = _batch_class()
        for chunk in _chunk_subgraphs(subgraphs, QUANTIZER_MAX_BATCH_NODES):
            batch = batch_cls.from_data_list(chunk)
            batch = batch.to(self.device)
            h_V = (batch.node_s, batch.node_v)
            h_E = (batch.edge_s, batch.edge_v)
            emb = self.model.get_embedding(h_V, batch.edge_index, h_E)
            pooled = _scatter_mean()(emb, batch.batch, dim=0)
            normed = F.normalize(pooled, p=2, dim=1).detach().cpu().numpy()
            labels = self.cluster.predict(normed.astype("float32", copy=False))
            tokens.extend(int(x) for x in labels)
        if len(tokens) != len(graph.aa_seq):
            raise RuntimeError(
                f"{pdb_path.name}: quantizer produced {len(tokens)} tokens "
                f"for {len(graph.aa_seq)} residues"
            )
        return graph.aa_seq, tokens


def _chunk_subgraphs(subgraphs: list, max_nodes: int) -> list[list]:
    chunks: list[list] = []
    current: list = []
    nodes = 0
    for item in subgraphs:
        n = int(item.num_nodes)
        if current and nodes + n > max_nodes:
            chunks.append(current)
            current, nodes = [], 0
        current.append(item)
        nodes += n
    if current:
        chunks.append(current)
    return chunks


def _scatter_mean():
    try:
        from torch_scatter import scatter_mean

        return scatter_mean
    except Exception:  # noqa: BLE001 - shim installed
        import torch_scatter

        return torch_scatter.scatter_mean


def _batch_class():
    """torch_geometric Batch if available, else a vendored mini implementation."""
    try:
        from torch_geometric.data import Batch

        return Batch
    except Exception:  # noqa: BLE001 - fall back to shim
        return _MiniBatch


class _MiniData:
    """Attribute-bag stand-in for torch_geometric.data.Data (pure subgraphs)."""

    def __init__(self, **kwargs):
        for key, value in kwargs.items():
            setattr(self, key, value)

    @property
    def num_nodes(self) -> int:
        return int(self.node_s.shape[0])

    def to(self, device):
        torch, _ = _load_torch()
        for key, value in list(self.__dict__.items()):
            if torch.is_tensor(value):
                setattr(self, key, value.to(device))
        return self


class _MiniBatch(_MiniData):
    """Minimal Batch.from_data_list for stacked node/edge tensors + edge_index."""

    @classmethod
    def from_data_list(cls, data_list: list[_MiniData]) -> "_MiniBatch":
        torch, _ = _load_torch()
        node_keys = ("node_s", "node_v", "edge_s", "edge_v")
        edge_index = None
        node_parts = {k: [] for k in node_keys}
        batch_vec = []
        offset = 0
        for gid, data in enumerate(data_list):
            for key in node_keys:
                node_parts[key].append(getattr(data, key))
            ei = getattr(data, "edge_index")
            edge_index = (
                ei if edge_index is None else torch.cat([edge_index, ei + offset], dim=1)
            )
            batch_vec.append(torch.full((data.num_nodes,), gid, dtype=torch.long))
            offset += data.num_nodes
        batch = cls(
            node_s=torch.cat(node_parts["node_s"], dim=0),
            node_v=torch.cat(node_parts["node_v"], dim=0),
            edge_s=torch.cat(node_parts["edge_s"], dim=0),
            edge_v=torch.cat(node_parts["edge_v"], dim=0),
            edge_index=edge_index,
            batch=torch.cat(batch_vec, dim=0),
        )
        return batch


class ProSSTScorer:
    """ProSST-2048 masked-LM scorer, zs_01 masked-marginal convention."""

    name = SCAN_MODEL_NAME

    def __init__(
        self,
        model_id: str = MODEL_ID,
        device: str = "mps",
        dtype: str = "float32",
        *,
        tie_head: bool = True,
    ):
        torch, _ = _load_torch()
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        self.model_id = model_id
        self.device = torch.device(device)
        self.tie_head = tie_head
        torch_dtype = getattr(torch, dtype)
        t0 = time.time()
        self.tokenizer = AutoTokenizer.from_pretrained(
            model_id, trust_remote_code=True, local_files_only=True
        )
        self.model = AutoModelForMaskedLM.from_pretrained(
            model_id, trust_remote_code=True, local_files_only=True, dtype=torch_dtype
        ).to(self.device).eval()
        # The checkpoint ships no cls.predictions.decoder.weight (module
        # docstring), so the freshly loaded head is random. Default path ties it
        # and verifies element-wise; --allow-untied-head exists only to
        # reproduce the legacy defect for the erratum evidence.
        self.lm_head_tie = _scored_head_report(self.model, torch, tie_head=tie_head)
        self.aa_to_id = {aa: int(self.tokenizer.convert_tokens_to_ids(aa)) for aa in AA20}
        for aa, tid in self.aa_to_id.items():
            if tid <= CLS_ID or tid >= MASK_ID:
                raise ValueError(f"unexpected token id {tid} for AA {aa}")
        if int(self.tokenizer.mask_token_id) != MASK_ID:
            raise ValueError(
                f"mask_token_id={self.tokenizer.mask_token_id}, expected {MASK_ID}"
            )
        self.load_s = time.time() - t0
        n_params = sum(p.numel() for p in self.model.parameters())
        print(
            f"[{self.name}] loaded in {self.load_s:.1f}s params={n_params / 1e6:.1f}M "
            f"device={self.device} dtype={dtype} "
            f"lm_head={self.lm_head_tie['status']} "
            f"({self.lm_head_tie.get('weight_sha256', '')[:12]})",
            flush=True,
        )
        if self.lm_head_tie["status"] not in TIED_HEAD_STATUSES:
            print(
                f"[{self.name}] WARNING: scoring on the UNTIED (random) decoder — "
                "these scores are not reproducible across loads",
                flush=True,
            )

    @_lazy_no_grad
    def log_probs_at_masked_positions(
        self, seq: str, positions_1based: list[int], structure_tokens: list[int]
    ) -> dict[int, "object"]:
        torch, F = _load_torch()
        if len(structure_tokens) != len(seq):
            raise ValueError(
                f"structure tokens {len(structure_tokens)} != sequence {len(seq)}"
            )
        base_ids = [CLS_ID] + [self.aa_to_id[aa] for aa in seq] + [EOS_ID]
        ss_ids = tokenize_structure_sequence(structure_tokens)
        if len(ss_ids) != len(base_ids):
            raise ValueError(f"ss_input_ids {len(ss_ids)} != input_ids {len(base_ids)}")
        out: dict[int, object] = {}
        L = len(seq)
        positions = sorted(set(positions_1based))
        for pos in positions:
            if pos < 1 or pos > L:
                raise ValueError(f"position {pos} out of range L={L}")
        batch = FORWARD_BATCH if self.device.type == "cpu" else 1
        for start in range(0, len(positions), batch):
            chunk = positions[start:start + batch]
            # one row per unique masked position: identical context, one MASK
            # each — n positions share one (n, L+2) forward
            ids = torch.tensor(
                [base_ids] * len(chunk), dtype=torch.long, device=self.device
            )
            rows = torch.arange(len(chunk), device=self.device)
            cols = torch.tensor(chunk, dtype=torch.long, device=self.device)
            ids[rows, cols] = MASK_ID  # ids[0]=CLS -> residue pos lives at ids[pos]
            attn = torch.ones_like(ids)
            ss = torch.tensor(
                [ss_ids] * len(chunk), dtype=torch.long, device=self.device
            )
            logits = self.model(
                input_ids=ids, attention_mask=attn, ss_input_ids=ss
            ).logits[rows, cols]
            probs = F.log_softmax(logits.float(), dim=-1)
            for i, pos in enumerate(chunk):
                out[pos] = probs[i]
        return out

    def dllr_batch(
        self, seq: str, triples: list[tuple[int, str, str]], structure_tokens: list[int]
    ) -> list[float]:
        """triples: (pos_1based, mut_aa, wt_aa) -> ΔLLR = logP(mut) - logP(wt).

        ``seq`` is the scoring context (may already carry other substitutions
        for multi-mutant panel constructs; structure tokens must match it).
        The WT residue is taken from the triple - the reference residue at
        that position - NOT from the context sequence, so panel multi-sub
        constructs compare against the KPC-2 reference (zs_01 convention).
        """
        positions = [p for p, _, _ in triples]
        lps = self.log_probs_at_masked_positions(seq, positions, structure_tokens)
        scores = []
        for pos, mut_aa, wt_aa in triples:
            if wt_aa == mut_aa:
                raise ValueError(f"pos {pos}: wt_aa == mut_aa == {wt_aa}")
            lp = lps[pos]
            scores.append(float(lp[self.aa_to_id[mut_aa]] - lp[self.aa_to_id[wt_aa]]))
        return scores


# ---------------------------------------------------------------------------
# two-load head check (the fail-closed proof that scoring is reproducible)
# ---------------------------------------------------------------------------


def head_probe(seq_len: int = 64) -> tuple[str, list[int], list[int]]:
    """Deterministic (sequence, structure tokens, positions) probe, no artifacts.

    A fresh KPC-2 prefix when ``data/processed/allele_seqs.fa`` is present, else
    a fixed synthetic peptide; structure tokens come from a seeded RNG so the
    probe itself is reproducible and needs neither PDBs nor the token cache.
    """
    seq = ""
    if REF_FASTA.is_file():
        try:
            seq = read_fasta_record(REF_FASTA, REF_SEQ_ID)[:seq_len]
        except (KeyError, ValueError):
            seq = ""
    if not seq:
        seq = (AA20 * 4)[:seq_len]
    import random

    rng = random.Random(20261102)
    tokens = [rng.randrange(2048) for _ in range(len(seq))]
    positions = sorted({1, len(seq) // 2, len(seq) - 1, len(seq)})
    return seq, tokens, positions


def two_load_head_check(
    model_id: str = MODEL_ID,
    device: str = "cpu",
    dtype: str = "float32",
    *,
    tie_head: bool = True,
) -> dict:
    """Score the same probe on two independent loads and compare.

    ``tie_head=True`` must give bit-identical log-probs (max abs delta == 0);
    anything else means the LM head is not pinned to the checkpoint embeddings
    and the whole scoring chain is unreproducible.
    """
    torch, _ = _load_torch()
    seq, tokens, positions = head_probe()
    probe_pos = positions[0]
    probe_wt = seq[probe_pos - 1]
    probe_mut = "W" if probe_wt != "W" else "A"
    loads: list[dict] = []
    for _ in range(2):
        scorer = ProSSTScorer(
            model_id=model_id, device=device, dtype=dtype, tie_head=tie_head
        )
        lps = scorer.log_probs_at_masked_positions(seq, positions, tokens)
        loads.append(
            {
                "head_status": scorer.lm_head_tie.get("status"),
                "head_sha256": scorer.lm_head_tie.get("weight_sha256", ""),
                "logp": {pos: lps[pos] for pos in positions},
                "dllr_example": scorer.dllr_batch(
                    seq, [(probe_pos, probe_mut, probe_wt)], tokens
                )[0],
            }
        )
    max_delta = 0.0
    for pos in positions:
        delta = (loads[0]["logp"][pos] - loads[1]["logp"][pos]).abs()
        max_delta = max(max_delta, float(delta.max()))
    return {
        "tie_head": tie_head,
        "device": device,
        "dtype": dtype,
        "probe": {"seq_len": len(seq), "positions": positions},
        "head_status": [loads[i]["head_status"] for i in range(2)],
        "head_sha256": [loads[i]["head_sha256"] for i in range(2)],
        "heads_identical": loads[0]["head_sha256"] == loads[1]["head_sha256"],
        "max_abs_delta_logp": max_delta,
        "identical_logp": max_delta == 0.0,
        "dllr_example": [loads[i]["dllr_example"] for i in range(2)],
    }


# ---------------------------------------------------------------------------
# structure token cache
# ---------------------------------------------------------------------------


def cache_path(variant: str) -> Path:
    return CACHE_DIR / f"{variant}.json"


def load_cached_tokens(
    variant: str, pdb_path: Path | None = None, *, allow_legacy: bool = False
) -> dict | None:
    """Cached token payload, or None on any miss.

    A cache entry is only valid for the exact PDB bytes it was quantized from:
    the payload carries that file's sha256 and a mismatch (re-fold, re-run of
    stage 5) is a miss, never a silent reuse. Pre-fingerprint caches are
    equally unusable **by default**; ``allow_legacy=True`` (CLI
    ``--legacy-token-cache``) accepts them when the caller takes over the
    verification — the payload's ``sequence`` must still equal the construct it
    is scored against (run_panel / run_kpc2_scan assert that). The accepted
    entry is annotated ``_legacy_pre_fingerprint`` plus the hash of the PDB that
    sits at that path now, and the provenance records ``token_cache_mode``.
    """
    path = cache_path(variant)
    if not path.exists() or path.stat().st_size == 0:
        return None
    try:
        data = json.loads(path.read_text())
    except (json.JSONDecodeError, OSError):
        return None
    if not isinstance(data.get("tokens"), list) or not data["tokens"]:
        return None
    if data.get("quantizer") != QUANTIZER_NAME:
        return None
    recorded = data.get("pdb_sha256")
    if not recorded:
        if not allow_legacy:
            return None
        data["_legacy_pre_fingerprint"] = True
        now = Path(pdb_path) if pdb_path is not None else Path(str(data.get("pdb", "")))
        try:
            data["_pdb_sha256_now"] = sha256_file(now) if now.is_file() else None
        except OSError:
            data["_pdb_sha256_now"] = None
        return data
    pdb = Path(pdb_path) if pdb_path is not None else Path(str(data.get("pdb", "")))
    if not pdb.is_file():
        return None
    try:
        if sha256_file(pdb) != recorded:
            return None
    except OSError:
        return None
    return data


def save_tokens(variant: str, pdb_path: Path, sequence: str, tokens: list[int]) -> Path:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    payload = {
        "variant": variant,
        "pdb": str(pdb_path),
        "pdb_sha256": sha256_file(pdb_path),
        "quantizer": QUANTIZER_NAME,
        "n_tokens": len(tokens),
        "seq_len": len(sequence),
        "sequence": sequence,
        "tokens": tokens,
    }
    path = cache_path(variant)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload))
    tmp.rename(path)
    return payload


def ensure_structure_tokens(
    quantizer: "ProSSTQuantizer | None",
    variant: str,
    pdb_path: Path,
    force: bool = False,
    *,
    allow_legacy: bool = False,
) -> dict:
    """Return cached token payload; quantize+cache on miss (breakpoint resume).

    ``force`` skips the cache lookup entirely and re-quantizes ``pdb_path``.
    ``allow_legacy`` lets a pre-fingerprint cache entry through (see
    ``load_cached_tokens``); it never re-writes the cache.
    """
    cached = None if force else load_cached_tokens(variant, pdb_path, allow_legacy=allow_legacy)
    if cached is not None:
        return cached
    if quantizer is None:
        raise RuntimeError(f"{variant}: no cached tokens and quantizer unavailable")
    t0 = time.time()
    sequence, tokens = quantizer.quantize(pdb_path)
    payload = save_tokens(variant, pdb_path, sequence, tokens)
    print(
        f"[quantize] {variant} n={len(tokens)} wall={time.time() - t0:.1f}s",
        flush=True,
    )
    return payload


def token_fingerprint(pairs: list[tuple[str, list[int]]]) -> str:
    """Order-independent sha256 over (variant, tokens) — pins the structure tokens.

    Two runs with the same fingerprint scored on byte-identical structure
    tokens, so any difference in their scores is attributable to the LM side.
    """
    h = hashlib.sha256()
    for variant, tokens in sorted(pairs):
        h.update(variant.encode())
        h.update(b"=")
        h.update(",".join(str(int(t)) for t in tokens).encode())
        h.update(b"\n")
    return h.hexdigest()


def legacy_artifact_note(path: Path | None) -> dict | None:
    """Describe the pre-fix artifact this recompute supersedes (sha if present)."""
    if path is None or not Path(path).is_file():
        return None
    path = Path(path)
    sidecar = path.with_name(path.stem + ".sha256")
    recorded = sidecar.read_text().split()[0] if sidecar.is_file() else None
    actual = sha256_file(path)
    return {
        "path": str(path),
        "sha256": actual,
        "sha256_recorded_in_sidecar": recorded,
        "sidecar_matches": recorded == actual if recorded else None,
        "n_rows": max(sum(1 for _ in path.open()) - 1, 0),
    }


def write_provenance(path: Path, payload: dict, allow_overwrite: bool) -> None:
    if path.exists() and not allow_overwrite:
        raise SystemExit(f"refusing to overwrite existing {path} (use --allow-overwrite)")
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    tmp.rename(path)
    digest = sha256_file(path)
    path.with_name(path.stem + ".sha256").write_text(f"{digest}  {path.name}\n")


# ---------------------------------------------------------------------------
# readiness / main flows
# ---------------------------------------------------------------------------


def readiness(structures: Path) -> dict:
    foldseek = shutil.which("foldseek")
    try:
        from huggingface_hub import snapshot_download

        prosst = snapshot_download(MODEL_ID, local_files_only=True)
    except Exception:  # noqa: BLE001 - readiness probe only
        prosst = None
    code_root = PROSST_CODE_ROOT if (
        PROSST_CODE_ROOT / "prosst" / "structure"
    ).is_dir() else None
    try:
        import torch_geometric  # noqa: F401

        pyg = "installed"
    except Exception:  # noqa: BLE001
        pyg = "missing:mini_shim_builtin"
    try:
        import torch_scatter  # noqa: F401

        tsc = "installed"
    except Exception:  # noqa: BLE001
        tsc = "missing:shim_builtin"
    report = {
        "prosst_2048": prosst or f"missing:{MODEL_ID}",
        "prosst_code": str(code_root) if code_root else "missing:third_party/ProSST",
        "torch_geometric": pyg,
        "torch_scatter": tsc,
        "foldseek": foldseek or "absent",
        "foldseek_note": FOLDSEEK_NOTE,
        "structures_n": len(list(structures.glob("*.pdb"))),
        "structures_dir": str(structures),
        "cached_tokens_n": len(list(CACHE_DIR.glob("*.json"))) if CACHE_DIR.exists() else 0,
    }
    report["score_ready"] = bool(prosst and code_root)
    return report


def _quantizer_or_none() -> ProSSTQuantizer | None:
    try:
        return ProSSTQuantizer()
    except Exception as exc:  # noqa: BLE001 - degrade to cache-only
        print(f"[warn] quantizer unavailable: {exc}", flush=True)
        return None


def run_panel(
    scorer: ProSSTScorer,
    structures: Path,
    summary_path: Path,
    limit: int | None = None,
    force: bool = False,
    *,
    out_dir: Path | None = None,
    suffix: str = "",
    allow_legacy_cache: bool = False,
    allow_overwrite: bool = False,
    superseded: Path | None = None,
    extra_provenance: dict | None = None,
) -> Path:
    out_dir = Path(out_dir) if out_dir is not None else OUT_DIR
    out_path = out_dir / f"scores{suffix}.csv"
    if out_path.exists() and not allow_overwrite:
        raise SystemExit(
            f"refusing to overwrite existing {out_path} — pass --out-suffix for a "
            "new file or --allow-overwrite to replace it deliberately"
        )
    ref = read_fasta_record(REF_FASTA, REF_SEQ_ID)
    if len(ref) != 293:
        raise SystemExit(f"panel reference {REF_SEQ_ID} length {len(ref)} != 293")
    constructs = read_fasta_records(structures / "variants.fasta")

    with summary_path.open() as handle:
        rows = list(csv.DictReader(handle))
    ok_rows = [r for r in rows if r["status"] == "ok"]
    if limit is not None:
        ok_rows = ok_rows[:limit]
    quantizer = _quantizer_or_none()

    out_rows: list[dict] = []
    counts = {"ok": 0, "error": 0}
    token_pairs: list[tuple[str, list[int]]] = []
    legacy_tokens = 0
    for row in ok_rows:
        variant = row["variant"]
        pdb_path = structures / f"{variant}.pdb"
        try:
            if variant not in constructs:
                raise ValueError(f"{variant} missing from variants.fasta")
            construct = constructs[variant]
            if int(row["seq_len"]) != len(construct):
                raise ValueError(
                    f"summary seq_len={row['seq_len']} != fasta {len(construct)}"
                )
            payload = ensure_structure_tokens(
                quantizer, variant, pdb_path, force=force,
                allow_legacy=allow_legacy_cache,
            )
            tokens = [int(t) for t in payload["tokens"]]
            if payload.get("_legacy_pre_fingerprint"):
                legacy_tokens += 1
            pdb_seq = payload.get("sequence", "")
            if pdb_seq and pdb_seq != construct:
                raise ValueError("quantized PDB sequence != variants.fasta construct")
            if len(tokens) != len(construct):
                raise ValueError(
                    f"n_tokens={len(tokens)} != construct length {len(construct)}"
                )
            subs = mutations_from_alignment(
                ref,
                construct,
                variant=variant,
                expect_n_variants=int(row["n_variants"]) if len(ref) == len(construct) else None,
            )
            if subs:
                triples = [
                    (s["construct_pos"], s["mut_aa"], s["wt_aa"]) for s in subs
                ]
                score = sum(scorer.dllr_batch(construct, triples, tokens))
            else:
                score = 0.0  # WT baseline
            token_pairs.append((variant, tokens))
            out_rows.append(
                {
                    "variant": variant,
                    "prosst_score": f"{score:.6f}",
                    "n_tokens": len(tokens),
                    "structure_source": f"esmfold2:{pdb_path.name}",
                    "status": "ok",
                }
            )
            counts["ok"] += 1
            if counts["ok"] % 25 == 0:
                print(f"[panel] {counts['ok']}/{len(ok_rows)} scored", flush=True)
        except Exception as exc:  # noqa: BLE001 - per-variant isolation
            out_rows.append(
                {
                    "variant": variant,
                    "prosst_score": "",
                    "n_tokens": "",
                    "structure_source": f"esmfold2:{pdb_path.name}",
                    "status": f"error:{exc}",
                }
            )
            counts["error"] += 1
            print(f"[error] {variant}: {exc}", flush=True)

    out_path = out_dir / f"scores{suffix}.csv"
    if out_path.exists() and not allow_overwrite:
        raise SystemExit(
            f"refusing to overwrite existing {out_path} — pass --out-suffix for a "
            "new file or --allow-overwrite to replace it deliberately"
        )
    write_csv_atomic(
        out_path,
        out_rows,
        ["variant", "prosst_score", "n_tokens", "structure_source", "status"],
    )
    digest = sha256_file(out_path)
    (out_dir / f"scores{suffix}.sha256").write_text(f"{digest}  {out_path.name}\n")
    provenance = {
        "flow": "kpc_panel",
        "erratum": ERRATUM_ID,
        "produced_utc": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "lm_head": getattr(scorer, "lm_head_tie", {"status": "unknown"}),
        "model_id": getattr(scorer, "model_id", MODEL_ID),
        "device": str(getattr(scorer, "device", "")),
        "token_cache": {
            "dir": str(CACHE_DIR),
            "mode": ("legacy_pre_fingerprint_accepted" if allow_legacy_cache
                     else "pdb_sha256_required"),
            "n_legacy_entries_used": legacy_tokens,
            "tokens_sha256": token_fingerprint(token_pairs),
        },
        "structures": {"dir": str(structures), "summary": str(summary_path),
                       "summary_sha256": sha256_file(summary_path)},
        "counts": {"rows": len(out_rows), "ok": counts["ok"], "error": counts["error"]},
        "outputs": {"scores_csv": str(out_path), "scores_sha256": digest},
        "supersedes": legacy_artifact_note(superseded),
    }
    if extra_provenance:
        provenance.update(extra_provenance)
    write_provenance(
        out_dir / f"provenance{suffix or '_panel'}.json", provenance, allow_overwrite
    )
    print(
        f"[done] {out_path} ok={counts['ok']} error={counts['error']} "
        f"sha256={digest[:12]}",
        flush=True,
    )
    return out_path


def run_kpc2_scan(
    scorer: ProSSTScorer,
    structures: Path,
    force: bool = False,
    *,
    suffix: str = "",
    allow_legacy_cache: bool = False,
    allow_overwrite: bool = False,
    superseded: Path | None = None,
    extra_provenance: dict | None = None,
    wt_fasta: Path | None = None,
) -> Path:
    """KPC-2 single-mutant full scan (G3b口径), WT structure context.

    ``wt_fasta`` overrides ``data/raw/kpc2/kpc2_wt.fasta`` — that raw input only
    exists on win4070 (see ``data/raw/sha256sums.txt`` note), so a recompute on
    another machine needs a copy of the same 293-aa construct. Whatever file is
    used, the WT baseline construct in ``variants.fasta`` must match it residue
    for residue, so the sequence is never taken on faith.
    """
    wt_path = Path(wt_fasta) if wt_fasta is not None else KPC_WT_FASTA
    out_path = G3B_DIR / f"{scorer.name}__kpc2_full_scan{suffix}.csv"
    if out_path.exists() and out_path.stat().st_size > 0 and not force:
        print(f"[skip] {out_path.name} exists", flush=True)
        return out_path
    if out_path.exists() and not allow_overwrite:
        raise SystemExit(
            f"refusing to overwrite existing {out_path} — pass --out-suffix for a "
            "new file or --allow-overwrite to replace it deliberately"
        )

    wt = load_kpc2_wt(wt_path)
    constructs = read_fasta_records(structures / "variants.fasta")
    wt_construct = constructs.get(WT_BASELINE_VARIANT)
    if wt_construct is None:
        raise SystemExit(f"WT baseline {WT_BASELINE_VARIANT} missing from variants.fasta")
    if wt_construct != wt:
        raise SystemExit(
            f"WT baseline construct != {wt_path} sequence "
            "(panel reference and G3b gold WT diverge)"
        )
    pdb_path = structures / f"{WT_BASELINE_VARIANT}.pdb"
    quantizer = _quantizer_or_none()
    payload = ensure_structure_tokens(
        quantizer, WT_BASELINE_VARIANT, pdb_path, force=force,
        allow_legacy=allow_legacy_cache,
    )
    tokens = [int(t) for t in payload["tokens"]]
    if payload.get("_legacy_pre_fingerprint"):
        print("[warn] WT tokens are a pre-fingerprint cache entry (no pdb sha256)",
              flush=True)
    if payload.get("sequence") and payload["sequence"] != wt:
        raise SystemExit("cached WT tokens were quantized from a different sequence")
    if len(tokens) != len(wt):
        raise SystemExit(f"WT n_tokens={len(tokens)} != {len(wt)}")

    triples = [(pos, aa, wt[pos - 1]) for pos in range(1, len(wt) + 1) for aa in AA20
               if aa != wt[pos - 1]]
    if len(triples) != 293 * 19:
        raise SystemExit(f"unexpected pair count {len(triples)}")

    t0 = time.time()
    scores = scorer.dllr_batch(wt, triples, tokens)
    dt = time.time() - t0

    out_rows = [
        {
            "model": scorer.name,
            "mutant": f"{wt[p - 1]}{p}{a}",
            "sequential_pos": p,
            "wt_aa": wt[p - 1],
            "mut_aa": a,
            "dllr": f"{s:.6f}",
        }
        for (p, a, _), s in zip(triples, scores)
    ]
    G3B_DIR.mkdir(parents=True, exist_ok=True)
    write_csv_atomic(
        out_path,
        out_rows,
        ["model", "mutant", "sequential_pos", "wt_aa", "mut_aa", "dllr"],
    )
    digest = sha256_file(out_path)
    (G3B_DIR / f"{scorer.name}__kpc2_full_scan{suffix}.sha256").write_text(
        f"{digest}  {out_path.name}\n"
    )
    provenance = {
        "flow": "kpc2_full_scan",
        "erratum": ERRATUM_ID,
        "produced_utc": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "script": {"path": str(Path(__file__).resolve()),
                   "sha256": sha256_file(Path(__file__).resolve())},
        "lm_head": getattr(scorer, "lm_head_tie", {"status": "unknown"}),
        "model_id": getattr(scorer, "model_id", MODEL_ID),
        "device": str(getattr(scorer, "device", "")),
        "token_cache": {
            "dir": str(CACHE_DIR),
            "mode": ("legacy_pre_fingerprint_accepted" if allow_legacy_cache
                     else "pdb_sha256_required"),
            "wt_tokens_sha256": token_fingerprint([(WT_BASELINE_VARIANT, tokens)]),
        },
        "structures": {"dir": str(structures), "wt_pdb": str(pdb_path),
                       "wt_pdb_sha256": sha256_file(pdb_path) if pdb_path.is_file() else None},
        "kpc2_wt": {"path": str(wt_path), "sha256": sha256_file(wt_path),
                    "n_residues": len(wt),
                    "matches_panel_reference": wt_construct == wt},
        "counts": {"rows": len(out_rows), "masked_forwards": len(set(p for p, _, _ in triples))},
        "outputs": {"scan_csv": str(out_path), "scan_sha256": digest},
        "supersedes": legacy_artifact_note(superseded),
        "timing": {"score_s": round(dt, 1)},
    }
    if extra_provenance:
        provenance.update(extra_provenance)
    write_provenance(
        G3B_DIR / f"{scorer.name}__kpc2_full_scan{suffix or '_scan'}.provenance.json",
        provenance,
        allow_overwrite,
    )
    print(
        f"[done] {out_path.name} n={len(out_rows)} wall={dt:.1f}s sha256={digest[:12]}",
        flush=True,
    )
    return out_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--structures", type=Path, default=STRUCTURES_DEFAULT)
    parser.add_argument("--summary", type=Path, default=PANEL_SUMMARY)
    parser.add_argument("--model-id", default=MODEL_ID)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--check", action="store_true", help="readiness report only")
    parser.add_argument(
        "--self-check-head", action="store_true",
        help="load the scorer twice and compare probe log-probs: the tied arm "
             "must be bit-identical (fail-closed); the untied arm documents the "
             "legacy random-head defect",
    )
    parser.add_argument(
        "--head-check-out", type=Path, default=None,
        help="where to write the --self-check-head JSON (default stdout only)",
    )
    parser.add_argument("--scan-kpc2", action="store_true", help="G3b full scan")
    parser.add_argument("--no-panel", action="store_true", help="skip panel scoring")
    parser.add_argument("--device", default="mps", choices=["mps", "cpu"])
    parser.add_argument("--dtype", default="float32", choices=["float32", "bfloat16"])
    parser.add_argument("--force", action="store_true")
    parser.add_argument(
        "--out-suffix", default="",
        help="append to every output name (e.g. _tied -> scores_tied.csv) so an "
             "existing artifact is never replaced",
    )
    parser.add_argument(
        "--out-dir", type=Path, default=None,
        help="panel output directory (default results/prosst_kpc_panel)",
    )
    parser.add_argument(
        "--allow-overwrite", action="store_true",
        help="permit replacing an existing output (never needed with --out-suffix)",
    )
    parser.add_argument(
        "--legacy-token-cache", action="store_true",
        help="accept pre-fingerprint structure-token cache entries (no "
             "pdb_sha256 field): the tokens are quantizer output and are not "
             "affected by the LM-head defect, so an erratum recompute can reuse "
             "them. Recorded in the provenance as token_cache.mode.",
    )
    parser.add_argument(
        "--allow-untied-head", action="store_true",
        help="LEGACY DEFECT REPRODUCTION ONLY: score without tying the LM head, "
             "i.e. on the randomly initialised decoder. Output is stamped "
             "lm_head.status=untied_legacy and must never be cited.",
    )
    parser.add_argument(
        "--supersedes", type=Path, default=None,
        help="pre-fix artifact this run replaces; its sha256 is recorded in the "
             "provenance for the before/after comparison",
    )
    parser.add_argument(
        "--provenance-note", default="",
        help="free-text note stored in the provenance JSON",
    )
    parser.add_argument(
        "--kpc-wt-fasta", type=Path, default=None,
        help=f"KPC-2 WT construct fasta for --scan-kpc2 (default {KPC_WT_FASTA}, "
             "which only exists on win4070); the sequence is still cross-checked "
             "against variants.fasta before anything is scored",
    )
    args = parser.parse_args(argv)

    report = readiness(args.structures)
    print(json.dumps(report, indent=2))

    if args.self_check_head:
        if not report["score_ready"]:
            print("blocked: ProSST-2048 weights or ProSST code missing", file=sys.stderr)
            return 2
        tied = two_load_head_check(
            args.model_id, device=args.device, dtype=args.dtype, tie_head=True
        )
        legacy_defect: bool | None
        try:
            untied = two_load_head_check(
                args.model_id, device=args.device, dtype=args.dtype, tie_head=False
            )
            legacy_defect = bool(not untied["identical_logp"])
        except SystemExit as exc:
            # transformers<5 ties the head inside from_pretrained, so the legacy
            # random-decoder arm cannot be reproduced there. Report the tied arm,
            # but exit blocked rather than claim a defect we could not show.
            untied = {"status": "untied_arm_unavailable", "reason": str(exc)}
            legacy_defect = None
        payload = {
            "erratum": ERRATUM_ID,
            "model_id": args.model_id,
            "produced_utc": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "env": {
                "python": sys.version.split()[0],
                "transformers": _pkg_version("transformers"),
                "torch": _pkg_version("torch"),
                "numpy": _pkg_version("numpy"),
            },
            "tied": tied,
            "untied_legacy": untied,
            "verdict": {
                "fix_restores_reproducibility": bool(tied["identical_logp"]),
                "legacy_defect_reproduced": legacy_defect,
            },
        }
        print(json.dumps(payload, indent=2), flush=True)
        if args.head_check_out is not None:
            args.head_check_out.parent.mkdir(parents=True, exist_ok=True)
            args.head_check_out.write_text(
                json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
            )
            d = sha256_file(args.head_check_out)
            args.head_check_out.with_name(
                args.head_check_out.stem + ".sha256"
            ).write_text(f"{d}  {args.head_check_out.name}\n")
        if not tied["identical_logp"]:
            print(
                "FAIL-CLOSED: two tied loads still disagree — the head is not "
                "pinned to the checkpoint embeddings",
                file=sys.stderr,
            )
            return 3
        if legacy_defect is None:
            print(
                "blocked: the untied legacy arm is unavailable here (this "
                "transformers release already ties the head at load)",
                file=sys.stderr,
            )
            return 2
        return 0

    if args.check:
        return 0 if report["score_ready"] else 2
    if not report["score_ready"]:
        print("blocked: ProSST-2048 weights or ProSST code missing", file=sys.stderr)
        return 2

    out_dir = Path(args.out_dir) if args.out_dir is not None else OUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    scorer = ProSSTScorer(
        model_id=args.model_id, device=args.device, dtype=args.dtype,
        tie_head=not args.allow_untied_head,
    )
    extra = {
        "cli": {k: (str(v) if isinstance(v, Path) else v)
                for k, v in vars(args).items() if k != "self_check_head"},
        "note": args.provenance_note,
    }
    if not args.no_panel:
        run_panel(
            scorer, args.structures, args.summary, limit=args.limit, force=args.force,
            out_dir=out_dir, suffix=args.out_suffix,
            allow_legacy_cache=args.legacy_token_cache,
            allow_overwrite=args.allow_overwrite, superseded=args.supersedes,
            extra_provenance=extra,
        )
    if args.scan_kpc2:
        run_kpc2_scan(
            scorer, args.structures, force=args.force, suffix=args.out_suffix,
            allow_legacy_cache=args.legacy_token_cache,
            allow_overwrite=args.allow_overwrite, superseded=args.supersedes,
            extra_provenance=extra, wt_fasta=args.kpc_wt_fasta,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
