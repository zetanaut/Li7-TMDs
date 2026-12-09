#!/usr/bin/env python3
"""Direct native up-valence g31 slices with numerical and density screens.

Examples:
  python focused_g31.py --repo-root /path/to/Li7-TMDs --output-dir results
  python focused_g31.py --repo-root /path/to/Li7-TMDs --output-dir results --compute-only
  python focused_g31.py --output-dir results --plot-only

The calculation calls the repository's published dense quark driver. All
momenta are evaluated directly. Nuclear-width ranges describe model sensitivity.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

LABEL = "quark.g.31[1]"
MODEL_NAME = "A-BCR08_tree-v1"
WIDTHS = (0.09, 0.11, 0.13)
ANCHORS = (0.02, 0.08, 0.16, 0.25, 0.35, 0.45, 0.65, 0.8)
FLOOR_PROBES = (0.0, 0.002, 0.004, 0.008, 0.02, 0.04, 0.08, 0.12,
                0.20, 0.25, 0.32, 0.60, 1.0)
CACHE_VERSION = 1


def _json_write(path, value):
    temporary = path.with_name(path.name + ".part")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _configure(repo):
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ.setdefault(key, "1")
    sys.dont_write_bytecode = True
    repo = Path(repo)
    sys.path[:0] = [str(repo / "src"), str(repo)]
    os.chdir(repo)


def _source_metadata(repo):
    from phase2.production import MODEL
    from nuclear_model.impulse import MA
    from nuclear_model.spin import projector

    if MODEL.mode != "recoil" or not MODEL.transverse_recoil:
        raise ValueError("The focused calculation requires the canonical recoil configuration.")
    labels, constants, *_ = projector("quark")
    index = next(i for i, label in enumerate(labels) if label.id() == LABEL)
    if labels[index].n != 1 or not math.isclose(float(constants[index]), 1.0):
        raise ValueError("The published rank-one g31 weighting convention has changed.")
    sources = [repo / "models/lithium7/dense.py", repo / "nuclear_model/config.json"]
    for folder in ("src", "phase2", "nuclear_model", "recovery"):
        sources.extend(sorted((repo / folder).rglob("*.py")))
    runtime = {name: importlib.metadata.version(name)
               for name in ("numpy", "scipy", "sympy", "mpmath")}
    runtime["python"] = platform.python_version()
    computation = dict(
        cache_version=CACHE_VERSION,
        driver="models.lithium7.dense.task",
        model=asdict(MODEL), model_name=MODEL_NAME, flavor="u", label=LABEL,
        Q_GeV=math.sqrt(0.30), MA_GeV=MA, c_n=float(constants[index]), n=1,
        link="[+]", runtime=runtime,
        quadratures=[dict(order=[36, 24, 24], rmax_GeV=1.30, cutoff_GeV=0.85),
                     dict(order=[44, 30, 32], rmax_GeV=1.30, cutoff_GeV=0.85),
                     dict(order=[36, 24, 24], rmax_GeV=1.55, cutoff_GeV=1.10)],
        source_audit_order=[24, 16, 12],
        source_sha256={str(p.relative_to(repo)): _digest(p) for p in sorted(set(sources))},
    )
    serialized = json.dumps(computation, sort_keys=True, separators=(",", ":"))
    signature = hashlib.sha256(serialized.encode()).hexdigest()
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo,
                         capture_output=True, text=True)
    return computation, signature, (git.stdout.strip() if git.returncode == 0 else None)


def _cell_name(x, k, width):
    return f"u_x{x:.12f}_k{k:.12f}_a{width:.12f}.json"


def _compute_cell(job):
    from models.lithium7.dense import task

    x, k, width, cache_string, signature, refresh = job
    cache = Path(cache_string) / _cell_name(x, k, width)
    cell = dict(xbar=x, k_GeV=k, width_GeV=width)
    if cache.exists() and not refresh:
        saved = json.loads(cache.read_text())
        if saved.get("signature") != signature or saved.get("cell") != cell:
            raise ValueError(f"Stale or incompatible cell cache: {cache.name}. Use a new output directory or --refresh-cache.")
        return saved["row"], True
    rows = task(("quark", x, k, width))
    selected = [r for r in rows if r["flavor"] == "u" and r["label"] == LABEL]
    if len(selected) != 1:
        raise ValueError("The dense driver did not return exactly one up-valence g31 row.")
    row = {name: (float(value) if hasattr(value, "item") else value)
           for name, value in selected[0].items()}
    _json_write(cache, dict(signature=signature, cell=cell, row=row))
    return row, False


def _archived_rows(repo):
    import pandas as pd

    path = repo / "results/final_model/octupoles.csv"
    if not path.exists():
        raise FileNotFoundError("The public results/final_model/octupoles.csv is required for overlap validation.")
    archive = pd.read_csv(path, float_precision="round_trip")
    archive = archive[(archive.model == MODEL_NAME) & (archive.flavor == "u")
                      & (archive.label == LABEL) & (archive.plot_link == "[+]")]
    result = {}
    for row in archive.to_dict("records"):
        key = round(row["xbar"], 12), round(row["k_GeV"], 12)
        if key in result:
            raise ValueError("Duplicate archived up-valence g31 point.")
        result[key] = row
    return result, path


def _screen(rows, computation, archive, grid, probes, anchors):
    import numpy as np
    import pandas as pd

    table = pd.DataFrame(rows).rename(columns={"width": "width_GeV", "amplitude": "weighted"})
    table = table.sort_values(["xbar", "width_GeV", "k_GeV"]).reset_index(drop=True)
    table["Q_GeV"] = computation["Q_GeV"]
    table["xA"] = table.xbar / 7.0
    table["k2_GeV2"] = table.k_GeV ** 2
    table["c_n"] = computation["c_n"]
    table["n"] = 1
    table["MA_GeV"] = computation["MA_GeV"]
    table["raw_C"] = np.nan
    nonzero_k = table.k_GeV > 0
    table.loc[nonzero_k, "raw_C"] = (
        table.loc[nonzero_k, "weighted"] /
        (computation["c_n"] * table.loc[nonzero_k, "k_GeV"] / computation["MA_GeV"])
    )
    table["raw_C_error"] = np.nan
    table.loc[nonzero_k, "raw_C_error"] = (
        table.loc[nonzero_k, "error"] /
        (computation["c_n"] * table.loc[nonzero_k, "k_GeV"] / computation["MA_GeV"])
    )
    table["density"] = table.xA * table.weighted
    table["density_error"] = table.xA * table.error
    table["ratio"] = table.weighted / table.f00
    safe_den = table.f00 > table.f00_error
    table["ratio_error_bound"] = np.nan
    table.loc[safe_den, "ratio_error_bound"] = (
        (table.loc[safe_den, "error"] * table.loc[safe_den, "f00"] +
         abs(table.loc[safe_den, "weighted"]) * table.loc[safe_den, "f00_error"]) /
        (table.loc[safe_den, "f00"] *
         (table.loc[safe_den, "f00"] - table.loc[safe_den, "f00_error"]))
    )
    table["peak_f00"] = table.groupby(["xbar", "width_GeV"]).f00.transform("max")
    table["density_fraction_of_peak"] = table.f00 / table.peak_f00
    table["denominator_ok"] = (table.f00 > 0) & (table.f00 > 8 * table.f00_error)
    table["density_floor_ok"] = table.f00 >= 0.01 * table.peak_f00
    table["source_spectral_ok"] = table.negative_fraction <= 0.01
    table["nuclear_spectral_ok"] = table.eig >= -8 * table.matrix_error
    table["resolved"] = (abs(table.weighted) > 8 * table.error) & (table.error <= .005 * abs(table.weighted))
    table["source_domain"] = "native_quark_support"
    # The driver records a gluon fit-interval diagnostic for every species.
    # It does not define an empirical acceptance interval for the quark input.
    table = table.rename(columns={"outside_fit_fraction": "gluon_interval_fraction_not_applied"})
    table["empirical_fit_coverage_available"] = False
    table["structural_zero"] = table.k_GeV == 0
    table["zero_residual_ok"] = table.structural_zero & (abs(table.weighted) <= 8 * table.error)
    if not table.loc[table.structural_zero, "zero_residual_ok"].all():
        raise ArithmeticError("A directly evaluated k=0 first harmonic is inconsistent with its numerical error.")
    base = table.denominator_ok & table.density_floor_ok & table.source_spectral_ok & table.nuclear_spectral_ok
    table["accepted_zero"] = base & table.zero_residual_ok
    table["archive_overlap"] = False
    table["archive_acceptance_ok"] = True
    overlap = []
    for idx, row in table[table.width_GeV == .11].iterrows():
        prior = archive.get((round(row.xbar, 12), round(row.k_GeV, 12)))
        if prior is None:
            continue
        delta = abs(row.weighted - prior["amplitude"])
        bound = 8 * (row.error + prior["error"]) + 1e-10
        if not delta <= bound:
            raise ArithmeticError(f"Archived-amplitude comparison failed at xbar={row.xbar}, k={row.k_GeV}.")
        den_bound = 8 * (row.f00_error + prior["f00_error"]) + 1e-10
        if not abs(row.f00 - prior["f00"]) <= den_bound:
            raise ArithmeticError("Archived unpolarized density comparison failed.")
        table.loc[idx, "archive_overlap"] = True
        table.loc[idx, "archive_acceptance_ok"] = bool(np.isfinite(prior["accepted_model_ratio"]))
        overlap.append(dict(xbar=row.xbar, k_GeV=row.k_GeV,
                            amplitude_abs_difference=delta, amplitude_bound=bound,
                            denominator_abs_difference=abs(row.f00 - prior["f00"])))
    accepted = base & (table.resolved | table.accepted_zero) & table.archive_acceptance_ok
    table["accepted_density"] = accepted
    table["accepted_ratio"] = accepted
    table["display_density"] = np.where(accepted, np.where(table.accepted_zero, 0.0, table.density), np.nan)
    table["display_ratio"] = np.where(accepted, np.where(table.accepted_zero, 0.0, table.ratio), np.nan)
    table["status"] = np.where(table.accepted_zero, "kinematic_zero",
                       np.where(accepted, "resolved_tree", "omitted"))
    reasons = []
    for row in table.itertuples():
        failed = []
        for flag, name in ((row.denominator_ok, "denominator"), (row.density_floor_ok, "density_floor"),
                           (row.source_spectral_ok, "constituent_spectrum"),
                           (row.nuclear_spectral_ok, "nuclear_spectrum"),
                           (row.archive_acceptance_ok, "archived_rejection")):
            if not flag:
                failed.append(name)
        if not row.resolved and not row.accepted_zero:
            failed.append("unresolved")
        reasons.append(";".join(failed))
    table["rejection_reason"] = reasons
    table["is_primary_grid"] = table.k_GeV.isin(grid)
    table["is_floor_probe"] = table.k_GeV.isin(probes)
    table["is_archived_anchor"] = table.k_GeV.isin(anchors)
    numeric = ["weighted", "error", "f00", "f00_error", "eig", "matrix_error", "negative_fraction"]
    if not np.isfinite(table[numeric].to_numpy()).all() or not (table.error > 0).all():
        raise ArithmeticError("Nonfinite physical diagnostics or invalid numerical error.")
    if table.duplicated(["xbar", "k_GeV", "width_GeV"]).any():
        raise ArithmeticError("Duplicate output cell.")
    return table, overlap


def _independent_checks(table, repo):
    """Compare representative points with the direct central-order source audit."""
    import numpy as np
    import pandas as pd
    from phase2.convolution import direct, weighted, Spectator
    from phase2.production import MODEL
    from nuclear_model.spin import projector

    labels = projector("quark")[0]
    index = next(i for i, label in enumerate(labels) if label.id() == LABEL)
    source_checks = []
    central = table[table.width_GeV == .11]
    choices = [(x, k) for x, k in ((.3, .45), (.6, .25), (.6, float(table.k_GeV.max())))
               if ((central.xbar == x) & (central.k_GeV == k)).any()]
    backend = Spectator("quark", 0.0)
    for x, k in dict.fromkeys(choices):
        row = central[(central.xbar == x) & (central.k_GeV == k)].iloc[0]
        response, fraction = direct(x, k, replace(MODEL, ap=.11, ass=.11, cutoff=.85),
                                    backend, (36, 24, 24), 1.30, audit=True)
        w = weighted(response, backend.flavors)
        np.testing.assert_allclose(w[0, index], row.weighted, rtol=2e-11, atol=1e-11)
        np.testing.assert_allclose(w[0, 0], row.f00, rtol=2e-11, atol=1e-11)
        if bool(fraction[0, 0] <= .01) != bool(row.source_spectral_ok):
            raise ArithmeticError("The higher-order source audit changes the spectral decision.")
        source_checks.append(dict(xbar=x, k_GeV=k,
                                  central_source_negative_fraction=float(fraction[0, 0]),
                                  published_order_negative_fraction=float(row.negative_fraction),
                                  weighted_abs_difference=float(abs(w[0, index] - row.weighted)),
                                  acceptance_agrees=True))
    peak_path = repo / "models/lithium7/physical_checks/expected/physical_sensitivity_peak_recheck.csv"
    peak_checks = []
    if ((central.xbar == .6) & (central.k_GeV == .25)).any():
        if not peak_path.exists():
            raise FileNotFoundError("The public physical-check peak expectations are required for this benchmark.")
        expected = pd.read_csv(peak_path, float_precision="round_trip")
        for order in ((36, 24, 24), (44, 30, 32)):
            target = expected[(expected.flavor == "u") & (expected.order == str(order))].iloc[0]
            response = direct(.6, .25, replace(MODEL, ap=.11, ass=.11, cutoff=.85), backend, order, 1.30)
            w = weighted(response, backend.flavors)
            value, den = float(w[0, index]), float(w[0, 0])
            np.testing.assert_allclose([value, den, value / den],
                                       [target.g31_weighted, target.tree_f00, target.g31_ratio],
                                       rtol=2e-11, atol=1e-11)
            peak_checks.append(dict(order=list(order), weighted=value, f00=den,
                                    ratio=value / den, expected_ratio=float(target.g31_ratio),
                                    ratio_abs_difference=abs(value / den - target.g31_ratio)))
    return dict(central_order_source_checks=source_checks, peak_expectation_checks=peak_checks)


def plot_results(table, output_dir):
    """Plot the directly evaluated up-valence g31 density and matched ratio."""
    import csv
    import json
    from pathlib import Path

    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import AutoMinorLocator, MaxNLocator, ScalarFormatter

    required = {
        "xbar", "k_GeV", "width_GeV", "weighted", "error", "f00",
        "f00_error", "density", "ratio", "display_density", "display_ratio",
        "accepted_density", "accepted_ratio", "structural_zero", "accepted_zero",
    }
    missing = required.difference(table.columns)
    if missing:
        raise ValueError("Missing plotting columns: " + ", ".join(sorted(missing)))
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    records = table.to_dict(orient="records")
    xbars, widths, central_width = (0.30, 0.60), (0.09, 0.11, 0.13), 0.11

    def flag(value):
        if isinstance(value, (bool, np.bool_)):
            return bool(value)
        if isinstance(value, (int, float, np.integer, np.floating)) and value in (0, 1):
            return bool(value)
        if isinstance(value, str) and value.lower() in ("true", "false", "1", "0"):
            return value.lower() in ("true", "1")
        raise ValueError("Plot acceptance columns must contain explicit Boolean values.")

    def cell_key(row):
        return tuple(round(float(row[name]), 12)
                     for name in ("xbar", "width_GeV", "k_GeV"))

    selected = [row for row in records
                if round(float(row["xbar"]), 12) in xbars
                and round(float(row["width_GeV"]), 12) in widths]
    index = {}
    for row in selected:
        key = cell_key(row)
        if key in index:
            raise ValueError("Duplicate (xbar, width_GeV, k_GeV) plotting record.")
        index[key] = row
        k = float(row["k_GeV"])
        if not np.isfinite(k) or k < 0 or k > 1:
            raise ValueError("The focused figure requires 0 <= k_GeV <= 1.")
        zero = flag(row["structural_zero"])
        accepted_zero = flag(row["accepted_zero"])
        for quantity in ("density", "ratio"):
            shown = float(row["display_" + quantity])
            accepted = flag(row["accepted_" + quantity])
            if accepted != bool(np.isfinite(shown)):
                raise ValueError("Display values and acceptance flags disagree.")
            if accepted and zero:
                if not accepted_zero or shown != 0:
                    raise ValueError("A displayed structural zero requires accepted_zero and an exact zero.")
            elif accepted and shown != float(row[quantity]):
                raise ValueError("A nonzero display ordinate differs from its raw value.")

    colors = ("#276487", "#b04432")
    linestyles = ("-", (0, (5, 2.3)))
    panels = (
        ("density", 1.0, r"$x_A w_{31}^{u_v}$ [GeV$^{-2}$]", "(a) Weighted density"),
        ("ratio", 100.0, r"$100\,w_{31}^{u_v}/f_{00}^{u_v}$ [%]", "(b) Normalized response"),
    )
    style = {
        "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix", "text.usetex": False,
        "font.size": 9.5, "axes.labelsize": 10,
        "axes.titlesize": 9.5, "legend.fontsize": 9, "xtick.labelsize": 9,
        "ytick.labelsize": 9, "pdf.fonttype": 42, "axes.linewidth": 0.65,
        "lines.linewidth": 1.35, "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True, "savefig.facecolor": "white",
        "savefig.bbox": None, "savefig.transparent": False,
    }
    exported, curve_checks, band_checks = [], [], []
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.65))
        fig.subplots_adjust(left=.105, right=.982, bottom=.255, top=.79, wspace=.32)
        for ax, (quantity, factor, ylabel, title) in zip(axes, panels):
            ax.axhline(0, color=".65", linewidth=.5, zorder=0)
            ax.set(xlim=(0, 1), xlabel=r"$k_T^2$ [GeV$^2$]", ylabel=ylabel)
            ax.set_title(title, pad=7)
            ax.set_xticks(np.linspace(0, 1, 6))
            ax.xaxis.set_minor_locator(AutoMinorLocator(2))
            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
            formatter = ScalarFormatter(useMathText=True)
            formatter.set_powerlimits((-2, 2) if quantity == "density" else (-3, 3))
            formatter.set_useOffset(False)
            ax.yaxis.set_major_formatter(formatter)
            ax.tick_params(length=3, width=.6, pad=3)
            ax.margins(y=.13)

        for xbar, color, linestyle in zip(xbars, colors, linestyles):
            central = sorted((row for row in selected
                              if round(float(row["xbar"]), 12) == xbar
                              and round(float(row["width_GeV"]), 12) == central_width),
                             key=lambda row: float(row["k_GeV"]))
            if not central:
                raise ValueError(f"No central-width records for xbar={xbar}.")
            ks = np.array([float(row["k_GeV"]) for row in central])
            k2 = ks ** 2
            point_rows = []
            for row, k_sq in zip(central, k2):
                point_rows.append({
                    "xbar": xbar, "k_GeV": float(row["k_GeV"]),
                    "k2_GeV2": float(k_sq), "central_width_GeV": central_width,
                    "weighted_GeV_minus2": float(row["weighted"]),
                    "weighted_error_GeV_minus2": float(row["error"]),
                    "f00_GeV_minus2": float(row["f00"]),
                    "f00_error_GeV_minus2": float(row["f00_error"]),
                    "raw_density_GeV_minus2": float(row["density"]),
                    "display_density_GeV_minus2": float(row["display_density"]),
                    "raw_ratio": float(row["ratio"]),
                    "display_ratio": float(row["display_ratio"]),
                    "display_ratio_percent": 100.0 * float(row["display_ratio"]),
                    "accepted_density": flag(row["accepted_density"]),
                    "accepted_ratio": flag(row["accepted_ratio"]),
                    "structural_zero": flag(row["structural_zero"]),
                    "accepted_zero": flag(row["accepted_zero"]),
                    "status": str(row.get("status", "")),
                })
            for ax, (quantity, factor, _, _) in zip(axes, panels):
                raw = np.array([float(row[quantity]) for row in central])
                expected = factor * np.array([float(row["display_" + quantity])
                                              for row in central])
                accepted = np.array([flag(row["accepted_" + quantity]) for row in central])
                zeros = np.array([flag(row["structural_zero"]) for row in central])
                band_values = np.full((len(widths), len(central)), np.nan)
                for wi, width in enumerate(widths):
                    for ki, k in enumerate(ks):
                        row = index.get((xbar, width, round(float(k), 12)))
                        if row is not None and flag(row["accepted_" + quantity]):
                            band_values[wi, ki] = factor * float(row["display_" + quantity])
                band_ok = np.isfinite(band_values).all(axis=0)
                lower = np.where(band_ok, band_values.min(axis=0), np.nan)
                upper = np.where(band_ok, band_values.max(axis=0), np.nan)
                ax.fill_between(k2, lower, upper, where=band_ok, interpolate=False,
                                color=color, alpha=.15, linewidth=0, zorder=1)
                line, = ax.plot(k2, expected, color=color, linestyle=linestyle, zorder=3)
                actual_x = np.asarray(line.get_xdata(), dtype=float)
                actual_y = np.asarray(line.get_ydata(), dtype=float)
                exact = (np.array_equal(actual_x, k2)
                         and np.array_equal(actual_y, expected, equal_nan=True))
                if not exact:
                    raise AssertionError("The plotted line differs from the displayed input array.")
                nonzero = accepted & ~zeros
                difference = np.abs(actual_y[nonzero] - factor * raw[nonzero])
                zero_raw = np.abs(raw[accepted & zeros])
                curve_checks.append({
                    "xbar": xbar, "quantity": quantity, "display_factor": factor,
                    "input_points": len(central), "accepted_points": int(accepted.sum()),
                    "masked_points": int((~accepted).sum()),
                    "accepted_structural_zero_points": int((accepted & zeros).sum()),
                    "line_matches_display_columns_exactly": exact,
                    "nonzero_raw_max_absolute_difference": float(difference.max()) if difference.size else 0.0,
                    "accepted_zero_max_raw_absolute_residual": float(zero_raw.max()) if zero_raw.size else 0.0,
                })
                band_checks.append({
                    "xbar": xbar, "quantity": quantity, "widths_GeV": list(widths),
                    "points_accepted_at_all_three_widths": int(band_ok.sum()),
                    "masked_points": int((~band_ok).sum()),
                    "method": "minimum and maximum of three accepted direct evaluations",
                })
                for i, point in enumerate(point_rows):
                    point[quantity + "_band_lower"] = float(lower[i])
                    point[quantity + "_band_upper"] = float(upper[i])
                    point[quantity + "_band_accepted"] = bool(band_ok[i])
            exported.extend(point_rows)

        handles = [Line2D([], [], color=color, linestyle=ls, label=rf"$\bar x={xbar:.2f}$")
                   for xbar, color, ls in zip(xbars, colors, linestyles)]
        handles.append(Patch(facecolor=".5", alpha=.18, edgecolor="none", label="width envelope"))
        fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.55, .995),
                   ncol=3, frameon=False, handlelength=2.5, columnspacing=1.7)
        fig.text(.55, .866, r"BCR08; $Q_0^2=0.30$ GeV$^2$; central $a=0.11$ GeV",
                 ha="center", va="center", fontsize=9)
        fig.text(.55, .105,
                 r"$w_{31}^{u_v}=(k_T/M_A)g_{31}^{u_v}$, $x_A=\bar x/7$; per unit target octupole",
                 ha="center", va="center", fontsize=9)
        fig.text(.55, .043, r"Bands: $a=0.09,\,0.11,\,0.13$ GeV (model sensitivity)",
                 ha="center", va="center", fontsize=8.5)
        metadata = {
            "Title": "Up-valence helicity octupole in lithium-7 at two momentum fractions",
            "Subject": "Native-scale weighted density and ratio per unit target octupole; oscillator-width sensitivity",
            "Keywords": "lithium-7, spin 3/2, helicity TMD, nuclear model",
        }
        pdf_path = output_dir / "li7_g31_high_x.pdf"
        png_path = output_dir / "li7_g31_high_x.png"
        fig.savefig(pdf_path, metadata=metadata)
        fig.savefig(png_path, dpi=220, metadata={"Title": metadata["Title"], "Description": metadata["Subject"]})
        plt.close(fig)

    with (output_dir / "plotted_points.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(exported[0]))
        writer.writeheader()
        writer.writerows(exported)
    validation = {
        "figure": "li7_g31_high_x.pdf", "width_inches": 6.8, "height_inches": 3.65,
        "input_rows": len(records), "selected_rows": len(selected),
        "exported_central_point_records": len(exported), "xbar": list(xbars),
        "central_width_GeV": central_width, "band_widths_GeV": list(widths),
        "native_Q0_squared_GeV2": 0.30, "xaxis": "k_T^2 [GeV^2]",
        "xaxis_limits_GeV2": [0.0, 1.0], "curves": curve_checks, "bands": band_checks,
        "all_line_arrays_match_display_columns_exactly": all(
            check["line_matches_display_columns_exactly"] for check in curve_checks),
        "interpolation_or_smoothing_applied": False, "band_statistical_coverage": None,
        "structural_zero_policy": "Only explicitly accepted_zero records may display a structural zero.",
        "mask_policy": "Excluded display values remain NaN; a band needs all three widths accepted.",
        "ratio_interpretation": "Weighted TMD ratio per unit target octupole, not an asymmetry.",
    }
    (output_dir / "plot_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    return validation

def _plot_only(output):
    import pandas as pd
    table_path = output / "focused_g31.csv"
    provenance = json.loads((output / "provenance.json").read_text())
    if _digest(table_path) != provenance["table_sha256"]:
        raise ValueError("The stored table differs from its recorded provenance.")
    table = pd.read_csv(table_path, float_precision="round_trip")
    result = plot_results(table, output)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo-root", type=Path, help="Public Li7-TMDs checkout, required for calculation.")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--points", type=int, default=121, help="Equally spaced base momentum samples including 0 and 1 GeV (default: 121).")
    parser.add_argument("--xbar", type=float, nargs="+", default=[.30, .60],
                        help="Momentum fractions; custom values require --compute-only.")
    parser.add_argument("--widths", type=float, nargs="+", default=list(WIDTHS), help="Common p/s oscillator widths in GeV; custom values require --compute-only.")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--refresh-cache", action="store_true", help="Recompute all requested cells, replacing their saved cache entries.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--compute-only", action="store_true")
    mode.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    output = args.output_dir.expanduser().resolve()
    if args.plot_only:
        _plot_only(output)
        return
    if args.repo_root is None:
        parser.error("--repo-root is required unless --plot-only is selected.")
    if not args.compute_only and (set(args.xbar) != {.30, .60} or set(args.widths) != set(WIDTHS)):
        parser.error("Custom fractions or widths require --compute-only; the focused plot uses xbar .30/.60 and widths .09/.11/.13.")
    if args.points < 2 or args.workers < 1 or any(not 0 < x < 1 for x in args.xbar):
        parser.error("Use at least two momentum points, positive worker count, and 0 < xbar < 1.")
    if any(not math.isfinite(w) or w <= 0 for w in args.widths):
        parser.error("Oscillator widths must be finite and positive.")
    repo = args.repo_root.expanduser().resolve()
    for name in ("models/lithium7/dense.py", "phase2/convolution.py", "nuclear_model/config.json"):
        if not (repo / name).is_file():
            parser.error(f"Missing model source: {name}")
    if output == repo:
        parser.error("Choose a separate output directory, not the repository root itself.")
    output.mkdir(parents=True, exist_ok=True)
    cache = output / "cache"
    cache.mkdir(exist_ok=True)
    original_cwd = Path.cwd()
    started = time.monotonic()
    try:
        _configure(repo)
        import numpy as np
        computation, signature, revision = _source_metadata(repo)
        metadata_path = cache / "metadata.json"
        if metadata_path.exists() and not args.refresh_cache:
            saved = json.loads(metadata_path.read_text())
            if saved.get("signature") != signature:
                raise ValueError("The cell cache uses different model sources, configuration, or runtime. Use a new output directory or --refresh-cache.")
        _json_write(metadata_path, dict(signature=signature, computation=computation))
        grid = sorted(set(float(round(k, 12)) for k in np.linspace(0., 1., args.points)))
        probes = list(FLOOR_PROBES)
        momenta = sorted(set(grid) | set(probes) | set(ANCHORS))
        fractions = sorted(set(args.xbar))
        widths = sorted(set(args.widths))
        jobs = [(x, k, width, str(cache), signature, args.refresh_cache)
                for x in fractions for width in widths for k in momenta]
        rows, reused = [], 0
        print(f"Calculating {len(jobs)} direct quark cells on {len(momenta)} momenta; {args.workers} workers.", flush=True)
        if args.workers == 1:
            results = map(_compute_cell, jobs)
            for i, (row, hit) in enumerate(results, 1):
                rows.append(row); reused += int(hit)
                if i % 50 == 0 or i == len(jobs):
                    print(f"Completed {i}/{len(jobs)} cells ({reused} reused).", flush=True)
        else:
            with ProcessPoolExecutor(max_workers=args.workers, initializer=_configure, initargs=(str(repo),)) as pool:
                for i, (row, hit) in enumerate(pool.map(_compute_cell, jobs), 1):
                    rows.append(row); reused += int(hit)
                    if i % 50 == 0 or i == len(jobs):
                        print(f"Completed {i}/{len(jobs)} cells ({reused} reused).", flush=True)
        archive, archive_path = _archived_rows(repo)
        table, overlaps = _screen(rows, computation, archive, grid, probes, ANCHORS)
        independent = _independent_checks(table, repo)
        table_path = output / "focused_g31.csv"
        temporary = table_path.with_suffix(".csv.part")
        table.to_csv(temporary, index=False, float_format="%.17g")
        temporary.replace(table_path)
        extrema = []
        for (x, width), group in table[table.accepted_ratio & ~table.structural_zero].groupby(["xbar", "width_GeV"]):
            row = group.loc[group.ratio.abs().idxmax()]
            extrema.append(dict(xbar=float(x), width_GeV=float(width), k_GeV=float(row.k_GeV),
                                ratio=float(row.ratio), weighted=float(row.weighted), f00=float(row.f00),
                                density_fraction_of_peak=float(row.density_fraction_of_peak)))
        validation = dict(status="passed", rows=len(table), direct_cells=len(jobs), cache_cells_reused=reused,
                          accepted_density_rows=int(table.accepted_density.sum()),
                          accepted_ratio_rows=int(table.accepted_ratio.sum()),
                          accepted_kinematic_zeros=int(table.accepted_zero.sum()),
                          unresolved_rows=int((~table.resolved & ~table.structural_zero).sum()),
                          excluded_rows=int((~table.accepted_ratio).sum()),
                          archived_overlap_count=len(overlaps), archived_overlaps=overlaps,
                          maximum_archived_amplitude_difference=max((r["amplitude_abs_difference"] for r in overlaps), default=0.),
                          sampled_absolute_ratio_extrema=extrema,
                          source_domain="BCR native support; no gluon fit-interval screen applied",
                          zero_policy="k=0 only, direct residual within eight absolute errors and all density/spectral screens",
                          **independent, elapsed_seconds=time.monotonic() - started)
        _json_write(output / "validation.json", validation)
        provenance = dict(study="Native up-valence g31 transverse-momentum slices", label=LABEL,
                          source_repository="https://github.com/zetanaut/Li7-TMDs", source_revision=revision,
                          computation=computation, cache_signature=signature,
                          presentation_runtime={name: importlib.metadata.version(name)
                                                for name in ("pandas", "matplotlib")},
                          sampling=dict(xbar=fractions, widths_GeV=widths, base_points=args.points,
                                        k_GeV=momenta, denominator_probes_GeV=probes,
                                        archived_anchors_GeV=list(ANCHORS)),
                          screens=dict(numerator_error_multiplier=8, max_relative_numerator_error=.005,
                                       denominator_error_multiplier=8, sampled_density_floor=.01,
                                       max_source_negative_density_fraction=.01, nuclear_matrix_error_multiplier=8,
                                       preserve_archived_central_rejections=True),
                          uncertainty_description="Numerical error estimates and three separate nuclear-width predictions; no statistical coverage",
                          normalization=dict(weighted="c_n*(k_T/M_A)^n*C", density="x_A*weighted", ratio="weighted/tree_f00"),
                          archive_sha256=_digest(archive_path), table_sha256=_digest(table_path),
                          script_sha256=_digest(Path(__file__).resolve()))
        _json_write(output / "provenance.json", provenance)
        print(f"Saved {len(table)} rows; {len(overlaps)} archived overlaps passed; elapsed {validation['elapsed_seconds']:.1f} s.", flush=True)
        if not args.compute_only:
            plot_results(table, output)
    finally:
        os.chdir(original_cwd)


if __name__ == "__main__":
    main()
