"""Resumable ft03 queue; standard library only, execution requires --execute.

Run from the verified remote repair tree. Historical queue scripts are retained.
No epoch resume: interrupted training is retained and requires manual disposition.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

SEEDS = (42, 43, 44)
FOLDS = ("random", "family", "time")
SUPPORTED_FOLDS = FOLDS + ("genome_clonal",)
ACCEPTED = "FT03_REPEAT_ACCEPTED_DRIFT_AUDITED"
STATS_COMPLETE = "FT03_MULTITASK_THREESEED_EXPLORATORY_COMPLETE"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(value, indent=2) + "\n")
    temp.replace(path)


def hashes(paths):
    return {str(p): sha(p) for p in sorted(set(map(Path, paths)))}


def tree_files(path):
    return sorted(p for p in Path(path).rglob("*") if p.is_file())


def checkpoint_dir(fold):
    # Existing random weights retain their original location.
    base = Path("models/repair2_ft03_full")
    return base if fold == "random" else base / fold


def gpu_free():
    result = subprocess.run(
        ["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader"],
        capture_output=True, text=True, check=True)
    if result.stdout.strip():
        raise RuntimeError("GPU busy; no new GPU stage started")


def mps_free():
    """Conservative Python-job guard; ordinary desktop graphics are not excluded."""
    result = subprocess.run(["ps", "-axo", "pid=,comm="], capture_output=True,
                            text=True, check=True)
    busy = []
    for line in result.stdout.splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) != 2:
            continue
        pid, executable = int(parts[0]), parts[1]
        if (pid not in (os.getpid(), os.getppid())
                and Path(executable).name.lower().startswith("python")):
            busy.append(pid)
    if busy:
        raise RuntimeError(f"Other Python jobs on MPS host: {busy}; no stage started")


class Queue:
    def __init__(self, root, python, legacy, device="cuda"):
        if device not in ("cuda", "mps"):
            raise ValueError("queue device must be cuda or mps")
        self.root, self.python, self.legacy = Path(root), python, Path(legacy)
        self.device = device
        self.logs = self.root / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.stage = "preflight"

    def state(self, status, detail):
        atomic_json(self.root / "queue_state.json",
                    {"status": status, "time": time.time(), "detail": detail})

    def run(self, name, argv, gpu=False):
        self.stage = name
        if gpu:
            if self.device == "cuda":
                gpu_free()
            else:
                mps_free()
        self.state("RUNNING", name)
        started = time.monotonic()
        with (self.logs / f"{name}.log").open("a") as output:
            output.write(f"\nSTART {time.time()} {json.dumps(argv)}\n")
            output.flush()
            result = subprocess.run(argv, stdout=output, stderr=subprocess.STDOUT)
            seconds = int(time.monotonic() - started)
            output.write(f"\nEND rc={result.returncode} wall={seconds}s\n")
        with (self.root / "events.jsonl").open("a") as stream:
            stream.write(json.dumps({"stage": name, "argv": argv, "rc": result.returncode,
                                     "seconds": seconds, "time": time.time()}) + "\n")
        return result.returncode, seconds

    def sealed_stage(self, name, argv, inputs, output, validate, gpu=False):
        self.stage = name
        seal = self.root / "seals" / f"{name}.json"
        before = hashes(inputs)
        if seal.exists():
            record = read(seal)
            if (record["argv"] != argv or record["inputs"] != before
                    or record["outputs"] != hashes(tree_files(output))):
                raise RuntimeError(f"{name}: sealed inputs/outputs changed")
            validate()
            return
        if output.exists():
            raise RuntimeError(f"{name}: unsealed output retained; use a new queue root")
        rc, _ = self.run(name, argv, gpu=gpu)
        if rc:
            raise subprocess.CalledProcessError(rc, argv)
        validate()
        if before != hashes(inputs):
            raise RuntimeError(f"{name}: inputs changed during execution")
        atomic_json(seal, {"argv": argv, "inputs": before,
                           "outputs": hashes(tree_files(output))})

    def train(self, fold, seed):
        self.stage = f"train_{fold}_s{seed}"
        out = Path(f"results/repair2_ft03_full/{fold}/s{seed}")
        ckpt = checkpoint_dir(fold) / f"seed{seed}"
        required = [out / f"{name}_{fold}.csv" for name in
                    ("preds", "metrics", "joint_cazavi_meropenem", "joint_summary")]
        required += [out / f"provenance_{fold}.json", ckpt / "checkpoint.pt", ckpt / "meta.json"]
        log = self.logs / f"train_{fold}_s{seed}.log"
        if all(p.is_file() and p.stat().st_size for p in required):
            meta = read(ckpt / "meta.json")
            expected = {"outer_fold": fold, "seed": seed, "mode": "full",
                        "model": "esmc-300m",
                        "labels_sha256": sha("repair_inputs/labels_genome_drug.csv")}
            if any(meta.get(k) != v for k, v in expected.items()):
                raise RuntimeError(f"{self.stage}: checkpoint metadata mismatch")
            # Candidates only: actual backbone/prediction checks happen in acceptance.
            if not log.exists():
                log = self.legacy / "logs" / f"ft03_{fold}_s{seed}.log"
            if not log.exists():
                log = self.legacy / "logs" / f"train_{fold}_s{seed}.log"
            if not log.is_file():
                raise RuntimeError(f"{self.stage}: original training log missing")
            return out, ckpt, log, required
        if out.exists() or ckpt.exists():
            raise RuntimeError(f"{self.stage}: partial training retained; no overwrite")
        argv = [self.python, "-u", "scripts/ft_03_multitask_ordinal.py", "--seeds", str(seed),
                "--extra-drugs", "ceftazidime/avibactam", "--labels",
                "repair_inputs/labels_genome_drug.csv", "--splits-dir", "repair_inputs/splits",
                "--outer-fold", fold, "--exclude-alleles",
                "data/processed/study_b_d179y_exclusion.csv", "--full-finetune", "--model",
                "esmc-300m", "--out-dir", str(out), "--ckpt-dir", str(checkpoint_dir(fold)),
                "--device", self.device]
        rc, seconds = self.run(self.stage, argv, gpu=True)
        with (self.root / "seed_runs.tsv").open("a") as stream:
            stream.write(f"{fold}\tall19\t{seed}\t{rc}\t{seconds}\n")
        if rc:
            raise subprocess.CalledProcessError(rc, argv)
        if not all(p.is_file() and p.stat().st_size for p in required):
            raise RuntimeError(f"{self.stage}: training returned success without full outputs")
        return self.train(fold, seed)

    def execute(self, folds=FOLDS):
        folds = tuple(folds)
        if (not folds or len(set(folds)) != len(folds)
                or any(fold not in SUPPORTED_FOLDS for fold in folds)):
            raise ValueError(f"folds must be a nonempty unique subset of {SUPPORTED_FOLDS}")
        folds = tuple(fold for fold in SUPPORTED_FOLDS if fold in folds)
        scope = {"folds": list(folds), "seeds": list(SEEDS), "device": self.device}
        scope_path = self.root / "queue_scope.json"
        if scope_path.exists():
            previous = read(scope_path)
            previous.setdefault("device", "cuda")  # Earlier queues were CUDA-only.
            if previous != scope:
                raise RuntimeError("queue scope/device changed; use a new queue root")
        if not scope_path.exists():
            # Pre-scope roots always requested all three folds.
            if ((self.root / "queue_inputs.json").exists()
                    and (folds != FOLDS or self.device != "cuda")):
                raise RuntimeError("legacy queue scope is all folds; use a new queue root")
            atomic_json(scope_path, scope)
        import ft03_acceptance as acceptance
        import ft03_statistics as statistics
        for fold in folds:
            args = acceptance.build_parser().parse_args([
                "--fold", fold, "--labels", "repair_inputs/labels_genome_drug.csv",
                "--splits-dir", "repair_inputs/splits", "--out", str(self.root / "unused")])
            if not acceptance.all_ok(acceptance.verify_pins(args)):
                raise RuntimeError(f"{fold}: scientific input pins failed before training")
        common = [Path("repair_inputs/labels_genome_drug.csv")]
        for folder in ("scripts", "experiments"):
            common += list(Path(folder).glob("*.py"))
        # Pin scientific inputs as well as code, including split sidecars and ANI99 provenance.
        common += [Path("data/processed") / name for name in (
            "amrfinder_variants.csv", "allele_seqs.fa", "study_b_d179y_exclusion.csv",
            "audit_v3/g1_counts_with_clones.csv", "audit_v3/gene_inventory.csv",
            "genome_ani99/genome99_cluster.tsv", "genome_ani99/genome99_cluster.provenance.json",
            "exact_sequence_groups_v1.csv", "ambiguous_collection_dates_v1.csv",
            "exact_sequence_groups_v1.json", "ambiguous_collection_dates_v1.json")]
        common += list(Path("repair_inputs/splits").glob("*"))
        common = [p for p in common if not p.is_dir()]
        inputs = hashes(common)
        contract = self.root / "queue_inputs.json"
        if contract.exists() and read(contract) != inputs:
            raise RuntimeError("queue input/code contract changed; use a new queue root")
        if not contract.exists():
            atomic_json(contract, inputs)
        for fold in folds:
            entries = []
            for seed in SEEDS:
                if hashes(common) != inputs:
                    raise RuntimeError("queue inputs changed before training")
                entries.append(self.train(fold, seed))
            if hashes(common) != inputs:
                raise RuntimeError("queue inputs changed during training")
            accept = self.root / f"acceptance_{fold}"
            argv = [self.python, "experiments/ft03_acceptance.py", "--fold", fold,
                    "--labels", "repair_inputs/labels_genome_drug.csv", "--splits-dir",
                    "repair_inputs/splits", "--device", self.device, "--out", str(accept)]
            artifacts = []
            for seed, (out, ckpt, log, required) in zip(SEEDS, entries):
                argv += ["--seed-artifacts", f"{seed}={out}", "--checkpoint",
                         f"{seed}={ckpt / 'checkpoint.pt'}", "--log", f"{seed}={log}"]
                artifacts += required + [log]
            self.sealed_stage(f"accept_{fold}", argv, common + artifacts, accept,
                              lambda: statistics.verify_acceptance(accept, fold, "esmc-300m"),
                              gpu=True)
            # Freeze only this fold's costs, so later folds cannot invalidate its seal.
            sources = [self.legacy / "family_time_seed_runs.tsv",
                       self.legacy / "seed_runs.tsv", self.root / "seed_runs.tsv"]
            records = [r for p in sources for r in statistics.parse_cost_records(p, fold)]
            statistics.cost_rows(records)  # Reject ambiguous historical timings.
            cost = self.root / f"cost_{fold}.tsv"
            body = "".join(f"{fold}\tall19\t{r['seed']}\t{r['rc']}\t{r['wall_seconds']}\n"
                           for r in records)
            if cost.exists() and cost.read_text() != body:
                raise RuntimeError(f"{fold}: frozen cost evidence changed")
            if not cost.exists():
                cost.write_text(body)
            output = self.root / f"statistics_{fold}_repeat_a"
            argv = [self.python, "experiments/ft03_statistics.py", "--fold", fold,
                    "--acceptance", str(accept), "--prediction-source", "repeat_a",
                    "--labels", "repair_inputs/labels_genome_drug.csv", "--splits-dir",
                    "repair_inputs/splits", "--seed-runs", str(cost), "--out", str(output)]
            for seed, (out, _, _, _) in zip(SEEDS, entries):
                argv += ["--seed-artifacts", f"{seed}={out}"]
            if fold == "random":
                argv.append("--require-historical-rq5")

            def validate_stats():
                receipt = read(output / "receipt.json")
                if (receipt.get("status") != STATS_COMPLETE or receipt.get("fold") != fold
                        or receipt.get("prediction_source") != "repeat_a"
                        or receipt.get("seeds") != list(SEEDS)
                        or receipt.get("n_registered_heads") != 19
                        or receipt.get("n_graded_cells") != 17):
                    raise RuntimeError(f"{fold}: statistics receipt rejected")

            self.sealed_stage(f"stats_{fold}", argv,
                              common + artifacts + tree_files(accept) + [cost],
                              output, validate_stats)
        atomic_json(self.root / "queue_complete.json", {
            "status": "QUEUE_COMPLETE_FT03_ONLY", "folds": list(folds),
            "all_g4_complete": False, "independent_validation_passed": False})
        self.state("QUEUE_COMPLETE_FT03_ONLY", "requested folds verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, default=Path.cwd())
    parser.add_argument("--root", default="results/g4_ft03_queue_20261117")
    parser.add_argument("--legacy-root", default="results/g4_ft03_full_resume_20261116")
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--folds", nargs="+", choices=SUPPORTED_FOLDS, default=FOLDS,
                        help="Frozen queue scope; use a new root to change the requested folds")
    parser.add_argument("--device", choices=("cuda", "mps"), default="cuda")
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    if not args.execute:
        print("No execution. Inspect the remote tree and stop its old dispatcher before --execute.")
        return 0
    os.chdir(args.workdir)
    # Shared lock across queue roots. Old shell dispatchers do not respect this lock.
    lockpath = Path("results/.ft03_queue.lock")
    lockpath.parent.mkdir(parents=True, exist_ok=True)
    with lockpath.open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("Another ft03 queue holds the lock", file=sys.stderr)
            return 1
        queue = Queue(args.root, args.python, args.legacy_root, args.device)
        try:
            queue.execute(args.folds)
        except (Exception, KeyboardInterrupt) as exc:
            code = exc.returncode if isinstance(exc, subprocess.CalledProcessError) else 1
            code = code if code > 0 else 128 - code
            queue.state("FAILED_RETAINED", f"{queue.stage}: {exc}")
            complete = queue.root / "queue_complete.json"
            if complete.exists():
                complete.rename(queue.root / f"queue_complete.previous.{time.time_ns()}.json")
            print(f"FAILED_RETAINED: {queue.stage}: {exc}", file=sys.stderr)
            return code
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
