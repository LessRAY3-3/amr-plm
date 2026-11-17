"""Check an immutable Git commit using the existing local dependency environments.

No training, dependency installation, staging, hooks, or push is performed.
The checkout excludes untracked files and unstaged/staged workspace edits.
This checks source isolation, not a fresh dependency installation.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def git_environment() -> dict[str, str]:
    env = os.environ.copy()
    # A caller inside a Git hook may have these set for the original repository.
    for key in (
        "GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR",
        "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES", "GIT_PREFIX",
    ):
        env.pop(key, None)
    return env


def git(repo: Path, *args: str) -> str:
    return subprocess.check_output(
        ["git", "-c", "core.hooksPath=/dev/null", "-C", str(repo), *args],
        text=True,
        stderr=subprocess.PIPE,
        env=git_environment(),
    ).strip()


def resolve_commit(repo: Path, ref: str) -> str:
    return git(repo, "rev-parse", "--verify", "--end-of-options", f"{ref}^{{commit}}")


def source_checkout(repo: Path, commit: str, target: Path) -> None:
    subprocess.run(
        [
            "git", "-c", "core.hooksPath=/dev/null", "clone", "--quiet", "--shared",
            "--no-hardlinks", "--no-checkout", "--", str(repo), str(target),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=git_environment(),
    )
    git(target, "checkout", "--quiet", "--detach", commit)
    if git(target, "rev-parse", "HEAD") != commit:
        raise RuntimeError("checkout does not match the resolved commit")
    if git(target, "status", "--porcelain"):
        raise RuntimeError("source checkout is not clean before validation")


def run_checks(repo: Path, ref: str, out: Path) -> dict:
    # Do not resolve interpreter symlinks: doing so can bypass the venv.
    repo = repo.absolute()
    out = out.absolute()
    commit = resolve_commit(repo, ref)
    ci_python = repo / ".venv-ci/bin/python"
    full_python = repo / ".venv/bin/python"
    for executable in (ci_python, full_python):
        if not executable.is_file() or not os.access(executable, os.X_OK):
            raise FileNotFoundError(f"required environment interpreter: {executable}")
    # Never overwrite an earlier run, including one that failed.
    out.mkdir(parents=True, exist_ok=False)
    receipt = {
        "commit": commit,
        "requested_ref": ref,
        "started_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "status": "RUNNING",
        "scope": "Committed source only; existing dependency environments reused.",
        "checks": [],
    }

    def save() -> None:
        (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")

    save()
    try:
        with tempfile.TemporaryDirectory(prefix="source-", dir=out) as tmp:
            checkout = Path(tmp) / "checkout"
            source_checkout(repo, commit, checkout)
            commands = [
                ("ruff", [str(ci_python), "-m", "ruff", "check", "scripts", "experiments", "tests"]),
                ("ci_pytest", [str(ci_python), "-m", "pytest", "-q", "-m", "not slow"]),
                ("full_pytest", [str(full_python), "-m", "pytest", "-q", "-m", "not slow"]),
            ]
            env = git_environment()
            for name in ("PYTHONPATH", "PYTHONHOME", "PYTEST_ADDOPTS"):
                env.pop(name, None)
            env["MPLCONFIGDIR"] = str(Path(tmp) / "mpl")
            env["XDG_CACHE_HOME"] = str(Path(tmp) / "cache")
            for name, command in commands:
                print(f"[{commit[:12]}] {name}", flush=True)
                log = out / f"{name}.log"
                with log.open("wb") as stream:
                    result = subprocess.run(
                        command, cwd=checkout, env=env, stdout=stream, stderr=subprocess.STDOUT,
                    )
                receipt["checks"].append({
                    "name": name, "command": command, "exit_code": result.returncode,
                    "log": log.name, "sha256": hashlib.sha256(log.read_bytes()).hexdigest(),
                })
                save()
                if result.returncode:
                    receipt["status"] = "FAILED"
                    break
            else:
                receipt["status"] = "PASSED"
    except BaseException as exc:
        receipt["status"] = "INTERRUPTED" if isinstance(exc, KeyboardInterrupt) else "ERROR"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        receipt["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        save()
    return receipt


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).absolute().parents[1])
    parser.add_argument("--ref", default="HEAD", help="Commit/ref to resolve once before checks")
    parser.add_argument("--out", type=Path, required=True, help="New directory for logs and receipt")
    args = parser.parse_args()
    receipt = run_checks(args.repo, args.ref, args.out)
    print(f"{receipt['status']}: {receipt['commit']} ({args.out.absolute()})")
    return 0 if receipt["status"] == "PASSED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
