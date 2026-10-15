"""Make scripts/ importable so bare `from amr_contract import ...` resolves
when tests load 14/15/16 via importlib during collection."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
