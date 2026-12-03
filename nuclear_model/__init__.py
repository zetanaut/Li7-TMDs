"""Canonical p-shell impulse calculation for polarized lithium-7."""
from pathlib import Path
import sys

# The published companion exposes flat source modules.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
