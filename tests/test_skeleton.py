from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_docs_present():
    # Trivial skeleton check keeps CI green from day 1; remove/extend once
    # real tests land.
    assert (REPO_ROOT / "docs" / "proposal.md").is_file()
    assert (REPO_ROOT / "docs" / "literature_audit.md").is_file()
    assert (REPO_ROOT / "docs" / "methodology.md").is_file()
