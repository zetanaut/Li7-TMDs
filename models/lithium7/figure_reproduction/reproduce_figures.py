#!/usr/bin/env python3
"""Regenerate the six publication figures from the packaged numerical tables."""
from pathlib import Path
import shutil
import subprocess
import sys

root = Path(__file__).resolve().parent
for name in ("plot_retained.py", "plot_octupoles.py"):
    subprocess.run([sys.executable, str(root / name)], check=True)

focused = root.parent / "focused_g31"
work = root / "results" / "focused_g31"
work.mkdir(parents=True, exist_ok=True)
for name in ("focused_g31.csv", "provenance.json"):
    shutil.copyfile(focused / "reference_data" / name, work / name)
subprocess.run([sys.executable, str(focused / "focused_g31.py"),
                "--output-dir", str(work), "--plot-only"], check=True)
for name in ("li7_g31_high_x.pdf", "li7_g31_high_x.png"):
    shutil.copyfile(work / name, root.parent / "figures" / name)
print("The six publication figures have been regenerated from the stored tables.")
