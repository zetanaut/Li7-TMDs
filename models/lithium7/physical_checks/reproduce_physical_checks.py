#!/usr/bin/env python3
"""Reproduce the focused physical checks without editing model or archived data.

Usage:
    python reproduce_physical_checks.py REPO_ROOT --output-dir physical_check_rerun
    python reproduce_physical_checks.py REPO_ROOT --output-dir OUTPUT --check peak
    python reproduce_physical_checks.py REPO_ROOT --output-dir OUTPUT --check motion

REPO_ROOT is a Li7-TMDs checkout containing the central Pauli extension and
its canonical nuclear-model configuration. Install the repository's numerical
dependencies in the active Python environment. The script configures its own
import paths.

The peak check repeats the original direct convolution for quark g31 at
(xbar, k_T) = (0.60, 0.25 GeV), using both recorded quadrature settings.
It writes physical_sensitivity_peak_recheck.csv and .json. The motion check
repeats the four longitudinal/transverse recoil ablations at
(xbar, k_T) = (0.30, 0.45 GeV), writing native_motion_ablation.csv.

The supplied reference tables use the canonical configuration and native
constituent scales. Python bytecode writes are disabled, and the invocation
working directory is restored after the model's relative-config imports.
All output files go to the explicitly supplied output directory.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
import json
import os
from pathlib import Path
import sys
import time


def peak_check(output_dir: Path) -> None:
    import numpy as np
    from run_extension import Quarks
    from phase2.production import MODEL
    from phase2.convolution import direct, weighted
    from nuclear_model.spin import projector, joint

    backend = Quarks()
    labels = projector("quark")[0]
    index = next(i for i, label in enumerate(labels) if label.id() == "quark.g.31[1]")
    rows = []
    for order in [(36, 24, 24), (44, 30, 32)]:
        response = direct(.60, .25, MODEL, backend, order)
        w = weighted(response, backend.flavors)
        eigenvalues = np.linalg.eigvalsh(joint(response, "quark"))
        for flavor, i in [("u", 0), ("d", 1)]:
            rows.append(dict(
                flavor=flavor, xbar=.6, k_GeV=.25, width_GeV=.11,
                Q_GeV=np.sqrt(.3), order=str(order), tree_f00=w[i, 0],
                g31_weighted=w[i, index], g31_ratio=w[i, index] / w[i, 0],
                tree_nuclear_min_eigenvalue=eigenvalues[i, 0],
                signed_nuclear_min_eigenvalue=eigenvalues[i + 2, 0],
            ))
    csv_path = output_dir / "physical_sensitivity_peak_recheck.csv"
    with csv_path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    json_path = output_dir / "physical_sensitivity_peak_recheck.json"
    json_path.write_text(json.dumps(rows, indent=2) + "\n")
    print(json.dumps(rows, indent=2))
    print("Saved", csv_path, "and", json_path)


def motion_check(output_dir: Path) -> None:
    from central_pauli import CentralPauli
    from run_extension import Quarks
    from phase2.convolution import direct, weighted
    from phase2.production import MODEL
    from nuclear_model.spin import projector

    rows = []
    started = time.time()
    cases = [
        ("neither", "frozen", False),
        ("longitudinal_recoil", "recoil", False),
        ("transverse", "frozen", True),
        ("both", "recoil", True),
    ]
    for species, backend in [("gluon", CentralPauli(.414)), ("quark", Quarks())]:
        labels = projector(species)[0]
        for case, mode, transverse in cases:
            w = weighted(
                direct(.3, .45,
                       replace(MODEL, mode=mode, transverse_recoil=transverse),
                       backend, (36, 24, 24)),
                backend.flavors,
            )
            indices = ([("g", 3, 0)] if species == "gluon"
                       else [("u", 2, 0), ("d", 3, 1)])
            for flavor, i, denominator_index in indices:
                for label, value in zip(labels, w[i]):
                    rows.append(dict(
                        case=case, mode=mode, transverse_recoil=transverse,
                        flavor=flavor, xbar=.3, k_GeV=.45, width_GeV=MODEL.ap,
                        label=label.id(), K=label.K, m=label.m, n=label.n,
                        weighted=float(value), tree_f00=float(w[denominator_index, 0]),
                        ratio=float(value / w[denominator_index, 0]),
                    ))
            print(species, case, "elapsed_s", round(time.time() - started, 2), flush=True)
    output = output_dir / "native_motion_ablation.csv"
    with output.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("Saved", output, "rows", len(rows), "elapsed_s", time.time() - started, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repo_root", type=Path, help="Li7-TMDs checkout with the central Pauli extension.")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="Directory for reproduced CSV/JSON results.")
    parser.add_argument("--check", choices=("peak", "motion", "all"), default="all",
                        help="Check to reproduce (default: all).")
    args = parser.parse_args()
    repo_root = args.repo_root.expanduser().resolve()
    output_dir = args.output_dir.expanduser().resolve()
    expected = Path(__file__).resolve().parent / "expected"
    if output_dir == expected or expected in output_dir.parents:
        parser.error("Choose an output directory outside the reference tables in expected/.")
    for required in ("central_pauli.py", "run_extension.py", "phase2/convolution.py",
                     "phase2/production.py", "nuclear_model/config.json"):
        if not (repo_root / required).is_file():
            parser.error(f"Missing checkout file: {repo_root / required}")
    output_dir.mkdir(parents=True, exist_ok=True)
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(repo_root / "src"), str(repo_root)]
    original_cwd = Path.cwd()
    os.chdir(repo_root)
    try:
        if args.check in ("peak", "all"):
            peak_check(output_dir)
        if args.check in ("motion", "all"):
            motion_check(output_dir)
    finally:
        os.chdir(original_cwd)


if __name__ == "__main__":
    main()
