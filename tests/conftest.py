"""Make the in-repo package importable when the tests run from a fresh clone (`python -m pytest -q`)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
