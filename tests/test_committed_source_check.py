"""Exercise source isolation with tiny Git repositories, without running model code."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest


spec = importlib.util.spec_from_file_location(
    "committed_source_check", Path(__file__).parents[1] / "scripts/check_committed_source.py"
)
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)


def command(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


@pytest.fixture
def source(tmp_path):
    repo = tmp_path / "original repository"
    repo.mkdir()
    command(repo, "init", "-q")
    command(repo, "config", "user.name", "Fixture")
    command(repo, "config", "user.email", "fixture@example.invalid")
    command(repo, "config", "core.hooksPath", "/dev/null")
    command(repo, "config", "commit.gpgsign", "false")
    (repo / ".gitignore").write_text("private/\n")
    (repo / "tracked.txt").write_text("committed\n")
    command(repo, "add", ".gitignore", "tracked.txt")
    command(repo, "commit", "-qm", "fixture")
    return repo


def test_checkout_excludes_staged_unstaged_untracked_and_ignored(source, tmp_path):
    commit = checker.resolve_commit(source, "HEAD")
    (source / "tracked.txt").write_text("staged\n")
    command(source, "add", "tracked.txt")
    (source / "tracked.txt").write_text("unstaged\n")
    (source / "untracked.txt").write_text("not committed\n")
    (source / "private").mkdir()
    (source / "private/receipt.json").write_text("{}\n")
    before_status = command(source, "status", "--porcelain")
    before_index = command(source, "show", ":tracked.txt")
    target = tmp_path / "isolated checkout"
    checker.source_checkout(source, commit, target)
    assert (target / "tracked.txt").read_text() == "committed\n"
    assert not (target / "untracked.txt").exists()
    assert not (target / "private").exists()
    assert command(source, "status", "--porcelain") == before_status
    assert command(source, "show", ":tracked.txt") == before_index
    assert (source / "tracked.txt").read_text() == "unstaged\n"


def test_commit_identity_does_not_follow_a_moving_branch(source, tmp_path):
    original = checker.resolve_commit(source, "HEAD")
    (source / "tracked.txt").write_text("newer commit\n")
    command(source, "add", "tracked.txt")
    command(source, "commit", "-qm", "newer")
    target = tmp_path / "old commit"
    checker.source_checkout(source, original, target)
    assert command(target, "rev-parse", "HEAD") == original
    assert (target / "tracked.txt").read_text() == "committed\n"


def test_git_environment_cannot_redirect_the_isolated_checkout(source, tmp_path, monkeypatch):
    commit = checker.resolve_commit(source, "HEAD")
    monkeypatch.setenv("GIT_DIR", str(tmp_path / "missing-git-directory"))
    monkeypatch.setenv("GIT_WORK_TREE", str(source))
    monkeypatch.setenv("GIT_INDEX_FILE", str(tmp_path / "not-an-index"))
    target = tmp_path / "isolated"
    assert checker.resolve_commit(source, "HEAD") == commit
    checker.source_checkout(source, commit, target)
    assert checker.git(target, "rev-parse", "HEAD") == commit
    assert (target / "tracked.txt").read_text() == "committed\n"


def test_missing_environment_fails_before_creating_output(source, tmp_path):
    out = tmp_path / "checks"
    with pytest.raises(FileNotFoundError, match="required environment interpreter"):
        checker.run_checks(source, "HEAD", out)
    assert not out.exists()


def test_invalid_revision_is_not_interpreted_as_a_git_option(source):
    with pytest.raises(subprocess.CalledProcessError):
        checker.resolve_commit(source, "--help")


def install_fake_environments(repo):
    for name in (".venv-ci", ".venv"):
        binary = repo / name / "bin/python"
        binary.parent.mkdir(parents=True)
        binary.symlink_to(sys.executable)


@pytest.mark.parametrize("failed_check", [None, 0, 1, 2])
def test_check_outcomes_are_recorded_and_failure_stops_later_checks(
    source, tmp_path, monkeypatch, failed_check
):
    install_fake_environments(source)
    monkeypatch.setattr(checker, "source_checkout", lambda repo, commit, target: target.mkdir())
    calls = []
    original_run = subprocess.run

    def fake_run(args, **kwargs):
        # check_output also uses subprocess.run; leave Git calls intact.
        if args[0] == "git":
            return original_run(args, **kwargs)
        calls.append(args)
        assert "PYTHONPATH" not in kwargs["env"]
        assert "PYTEST_ADDOPTS" not in kwargs["env"]
        kwargs["stdout"].write(b"fixture test output\n")
        return subprocess.CompletedProcess(args, int(len(calls) - 1 == failed_check))

    monkeypatch.setenv("PYTHONPATH", str(source))
    monkeypatch.setenv("PYTEST_ADDOPTS", "--ignore=tests")
    monkeypatch.setattr(checker.subprocess, "run", fake_run)
    out = tmp_path / "check logs"
    receipt = checker.run_checks(source, "HEAD", out)
    assert receipt["status"] == ("PASSED" if failed_check is None else "FAILED")
    assert len(calls) == (3 if failed_check is None else failed_check + 1)
    assert json.loads((out / "receipt.json").read_text()) == receipt
    assert not list(out.glob("source-*"))
    for check in receipt["checks"]:
        assert (out / check["log"]).read_text() == "fixture test output\n"


def test_existing_output_is_never_overwritten(source, tmp_path):
    install_fake_environments(source)
    out = tmp_path / "existing"
    out.mkdir()
    receipt = out / "receipt.json"
    receipt.write_text("original\n")
    with pytest.raises(FileExistsError):
        checker.run_checks(source, "HEAD", out)
    assert receipt.read_text() == "original\n"
