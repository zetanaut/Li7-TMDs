#!/usr/bin/env python3
"""Regenerate the five publication figures from the packaged numerical tables."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for name in ("plot_retained.py", "plot_octupoles.py"):
    subprocess.run([sys.executable, str(root / name)], check=True)
print("The five publication figures have been regenerated from the stored tables.")
