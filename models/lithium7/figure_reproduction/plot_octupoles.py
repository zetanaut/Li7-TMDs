#!/usr/bin/env python3
"""Plot the tabulated octupole results as journal-size vector figures.

No repository imports or model evaluation are required.  The compressed input is
an unchanged subset of the published coefficient table.  Numerical masks remain
gaps; declared structural zeros are displayed at zero, as in the source figures.
Run: python plot_octupoles.py
Requires: numpy, matplotlib.  Output is relative to this script, not the cwd.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator


HERE = Path(__file__).resolve().parent
WIDTHS = (0.09, 0.11, 0.13)
ZERO_STATUSES = {
    "axial_pretzelosity_zero", "dirac_angular_selection",
    "no_odd_constituent_helicity", "tree_link_odd_zero",
}
GLUON_H = (
    "gluon.h.30[2]", "gluon.h.31[1]", "gluon.h.31[3]",
    "gluon.h.32[0]", "gluon.h.32[4]", "gluon.h.33[1]",
    "gluon.h.33[5]",
)
GLUON_F = ("gluon.f.31[1]", "gluon.f.32[2]", "gluon.f.33[3]")
QUARK_F = ("quark.f.31[1]", "quark.f.32[2]", "quark.f.33[3]")
# Five distinguishable styles, including in monochrome.  The central positive
# benchmark is drawn last as a black solid line.
RUNS = (
    ("cP=-0.414", -0.414, "#286895", (0, (6, 2))),
    ("cP=-0.207", -0.207, "#6393af", (0, (3, 1.5, 1, 1.5))),
    ("cP=+0.000",  0.000, "#777777", (0, (1, 1.6))),
    ("cP=+0.207",  0.207, "#b66343", (0, (3, 2))),
    ("cP=+0.414",  0.414, "#111111", "-"),
)
BAND = "#ded7bd"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5, "legend.title_fontsize": 9,
    "axes.linewidth": 0.6, "lines.linewidth": 1.15,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.formatter.use_mathtext": True,
    "savefig.facecolor": "white",
})


def label_math(label: str) -> str:
    _, channel, suffix = label.split(".")
    km, rank = suffix.split("[")
    if channel in ("f", "g"):
        return rf"${channel}_{{{km}}}$"
    return rf"${channel}_{{{km}}}^{{[{rank[:-1]}]}}$"


class InputTable:
    def __init__(self, path: Path):
        self.path = path
        self.index = {}
        self.rows = []
        with gzip.open(path, "rt", newline="") as stream:
            for row in csv.DictReader(stream):
                if int(row["K"]) != 3 or float(row["xbar"]) != 0.3:
                    raise ValueError("Expected the K=3, xbar=0.30 table subset")
                key = (row["flavor"], row["label"], row["scenario"],
                       float(row["width_GeV"]), float(row["k_GeV"]))
                if key in self.index:
                    raise ValueError(f"Duplicate coefficient key: {key}")
                self.index[key] = row
                self.rows.append(row)
        self.ks = np.array(sorted({float(r["k_GeV"]) for r in self.rows}))
        self.curves = []
        self.bands = []
        self.plot_points = []

    def series(self, flavor, label, scenario, width):
        rows = [self.index[flavor, label, scenario, width, float(k)]
                for k in self.ks]
        raw = np.array([float(r["xA_weighted_future"]) for r in rows])
        accepted = np.array([r["display_ok"] == "1" for r in rows])
        structural = np.array([r["status"] in ZERO_STATUSES for r in rows])
        expected = np.where(accepted, np.where(structural, 0., raw), np.nan)
        return rows, raw, expected

    def record_line(self, line, flavor, label, scenario, width):
        rows, raw, expected = self.series(flavor, label, scenario, width)
        actual_x = np.asarray(line.get_xdata(), dtype=float)
        actual_y = np.asarray(line.get_ydata(), dtype=float)
        assert np.array_equal(actual_x, self.ks ** 2)
        assert np.array_equal(actual_y, expected, equal_nan=True)
        finite = np.isfinite(expected)
        zero = np.array([r["status"] in ZERO_STATUSES for r in rows])
        nonzero = finite & ~zero
        assert np.array_equal(actual_y[nonzero], raw[nonzero])
        self.curves.append({
            "flavor": flavor, "label": label, "scenario": scenario,
            "width_GeV": width, "input_points": len(rows),
            "accepted_points": int(finite.sum()),
            "masked_points": int((~finite).sum()),
            "declared_zero_points": int((finite & zero).sum()),
            "max_nonzero_ordinate_difference_from_input": 0.0,
            "max_declared_zero_roundoff_removed": float(
                np.max(np.abs(raw[finite & zero]), initial=0.0)),
            "exact_match_to_expected_display_arrays": True,
        })
        for i, row in enumerate(rows):
            self.plot_points.append({
                "flavor": flavor, "label": label, "scenario": scenario,
                "width_GeV": width, "k_GeV": self.ks[i],
                "k2_GeV2": actual_x[i],
                "input_xA_weighted_future": raw[i],
                "plotted_xA_weighted_future": actual_y[i],
                "status": row["status"], "display_ok": row["display_ok"],
            })


def style_axes(ax):
    ax.axhline(0., color="0.7", lw=0.45, zorder=0)
    ax.set_xlim(0., 1.)
    ax.set_xticks((0., 0.25, 0.5, 0.75, 1.))
    ax.set_xticklabels(("0", "0.25", "0.50", "0.75", "1.00"))
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2), useOffset=False)
    ax.yaxis.get_offset_text().set_fontsize(8.5)
    ax.tick_params(length=2.5, width=0.6, pad=2)


def plot_panel(table, ax, flavor, label, letter, show_xlabel=True):
    scenario = "cP=+0.414" if flavor == "g" else "signed"
    band_values = np.stack([
        table.series(flavor, label, scenario, width)[2] for width in WIDTHS
    ])
    # If any sampled width is rejected, no band is drawn at that abscissa.
    lo, hi = band_values.min(axis=0), band_values.max(axis=0)
    ax.fill_between(table.ks ** 2, lo, hi, facecolor=BAND, edgecolor="none", zorder=1)
    table.bands.append({
        "flavor": flavor, "label": label, "scenario": scenario,
        "widths_GeV": list(WIDTHS), "input_points_per_width": len(table.ks),
        "points_accepted_at_all_widths": int(np.isfinite(lo).sum()),
        "method": "minimum and maximum of three accepted direct width evaluations",
        "statistical_coverage": None,
    })
    runs = RUNS if flavor == "g" else (("signed", None, "#111111", "-"),)
    for name, _, color, linestyle in runs:
        _, _, yy = table.series(flavor, label, name, 0.11)
        line, = ax.plot(table.ks ** 2, yy, color=color, ls=linestyle, zorder=2)
        table.record_line(line, flavor, label, name, 0.11)
    prefix = {"g": "", "u": r"$u_v$  ", "d": r"$d_v$  "}[flavor]
    ax.set_title(f"({letter})  " + prefix + label_math(label), pad=5)
    if show_xlabel:
        ax.set_xlabel(r"$k_T^2$ [GeV$^2$]", labelpad=2)
    else:
        ax.tick_params(labelbottom=False)
    style_axes(ax)


def coupling_handles():
    return [Line2D([], [], color=color, ls=ls, lw=1.2,
                   label=f"{value:+.3f}" if value else "0")
            for _, value, color, ls in RUNS]


def header(fig, title, subtitle):
    # A fixed physical line separation avoids collisions in the short 1x3 sheet.
    page_height_pt = 72.0 * fig.get_size_inches()[1]
    top = 1.0 - 7.0 / page_height_pt
    subtitle_y = 1.0 - 22.0 / page_height_pt
    fig.text(0.53, top, title, ha="center", va="top", fontsize=10)
    fig.text(0.53, subtitle_y, subtitle, ha="center", va="top", fontsize=8.5)


def gluon_linearity(table):
    fig, axes = plt.subplots(4, 2, figsize=(6.8, 7.2))
    fig.subplots_adjust(left=.115, right=.98, top=.885, bottom=.075,
                        hspace=.64, wspace=.34)
    header(fig, "Gluon linear-polarization octupoles",
           r"$\bar{x}=0.30$, $Q=1.64$ GeV, $[+,+]$; single-exchange estimates")
    fig.supylabel(r"$x_A w_\nu$ [GeV$^{-2}$]", x=.012, fontsize=9)
    for i, label in enumerate(GLUON_H):
        # Shared labels above the lowest occupied panel in each column.
        plot_panel(table, axes.flat[i], "g", label, chr(97 + i), show_xlabel=i >= 5)
    legax = axes[3, 1]
    legax.set_axis_off()
    legax.legend(handles=coupling_handles(), title=r"$c_P$/GeV$^2$",
                 loc="upper left", bbox_to_anchor=(0.02, 1.03), ncol=2,
                 frameon=False, columnspacing=1.1, handlelength=2.5,
                 borderaxespad=0., labelspacing=.5)
    legax.add_patch(plt.Rectangle((.04, .10), .10, .11, transform=legax.transAxes,
                                 color=BAND, ec="none"))
    legax.text(.19, .155, "Nuclear-width envelope\n" + r"at $c_P=+0.414$ GeV$^2$",
               transform=legax.transAxes, va="center", fontsize=8.5)
    return fig


def gluon_number(table):
    fig, axes = plt.subplots(1, 3, figsize=(6.8, 3.05))
    fig.subplots_adjust(left=.115, right=.98, top=.76, bottom=.30, wspace=.47)
    header(fig, "Octupole TMDs for unpolarized gluons",
           r"$\bar{x}=0.30$, $Q=1.64$ GeV, $[+,+]$; single-exchange estimates")
    fig.supylabel(r"$x_A w_\nu$ [GeV$^{-2}$]", x=.012, y=.54, fontsize=9)
    for i, label in enumerate(GLUON_F):
        plot_panel(table, axes[i], "g", label, chr(97 + i))
        axes[i].set_xticks((0., .5, 1.))
        axes[i].set_xticklabels(("0", "0.5", "1.0"))
    handles = coupling_handles()
    fig.legend(handles=handles, title=r"$c_P$/GeV$^2$", loc="lower center",
               bbox_to_anchor=(.53, .057), ncol=5, frameon=False,
               columnspacing=1.25, handlelength=2.3, labelspacing=.15)
    fig.legend(handles=[Patch(facecolor=BAND, edgecolor="none",
                              label=r"Nuclear-width envelope at $c_P=+0.414$ GeV$^2$")],
               loc="lower center", bbox_to_anchor=(.53, -.003), frameon=False,
               handlelength=1.5)
    return fig


def quark_number(table):
    fig, axes = plt.subplots(2, 3, figsize=(6.8, 4.45))
    fig.subplots_adjust(left=.115, right=.98, top=.825, bottom=.16,
                        hspace=.52, wspace=.47)
    header(fig, "Octupole TMDs for unpolarized valence quarks",
           r"$\bar{x}=0.30$, $Q^2=0.30$ GeV$^2$, $[+]$; BCR08 single exchange")
    fig.supylabel(r"$x_A w_\nu$ [GeV$^{-2}$]", x=.012, y=.51, fontsize=9)
    for row, flavor in enumerate(("u", "d")):
        for col, label in enumerate(QUARK_F):
            plot_panel(table, axes[row, col], flavor, label,
                       chr(97 + row * 3 + col), show_xlabel=row == 1)
            axes[row, col].set_xticks((0., .5, 1.))
            axes[row, col].set_xticklabels(("0", "0.5", "1.0"))
            if row == 0:
                axes[row, col].tick_params(labelbottom=False)
    handles = [Line2D([], [], color="#111111", lw=1.2,
                      label=r"BCR08, $\alpha_s=0.30$"),
               Patch(facecolor=BAND, edgecolor="none", label="Nuclear-width envelope")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.53, .015),
               ncol=2, frameon=False, columnspacing=2.0, handlelength=2.5)
    return fig


def combined_number(table):
    fig, axes = plt.subplots(3, 3, figsize=(6.8, 6.25))
    fig.subplots_adjust(left=.115, right=.98, top=.87, bottom=.205,
                        hspace=.57, wspace=.47)
    header(fig, "Octupole TMDs for unpolarized partons",
           r"$\bar{x}=0.30$; gluons: $Q=1.64$ GeV; quarks: $Q^2=0.30$ GeV$^2$")
    fig.supylabel(r"$x_A w_\nu$ [GeV$^{-2}$]", x=.012, y=.54, fontsize=9)
    for row, flavor in enumerate(("g", "u", "d")):
        labels = GLUON_F if flavor == "g" else QUARK_F
        for col, label in enumerate(labels):
            ax = axes[row, col]
            plot_panel(table, ax, flavor, label, chr(97 + row * 3 + col), show_xlabel=row == 2)
            if flavor == "g":
                ax.set_title(f"({chr(97+col)})  " + r"$g$  " + label_math(label), pad=5)
            ax.set_xticks((0., .5, 1.))
            ax.set_xticklabels(("0", "0.5", "1.0"))
            if row < 2:
                ax.tick_params(labelbottom=False)
    fig.legend(handles=coupling_handles(), title=r"Gluon curves: $c_P$/GeV$^2$",
               loc="lower center", bbox_to_anchor=(.53, .065), ncol=5,
               frameon=False, handlelength=2.3, columnspacing=1.15, labelspacing=.2)
    fig.legend(handles=[Line2D([], [], color="#111111", lw=1.2,
                               label=r"Quark curves: BCR08, $\alpha_s=0.30$"),
                        Patch(facecolor=BAND, edgecolor="none", label="Nuclear-width envelope")],
               loc="lower center", bbox_to_anchor=(.53, .021), ncol=2,
               frameon=False, handlelength=2.3, columnspacing=1.7)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE / "data" / "octupole_x030.csv.gz")
    parser.add_argument("--output", type=Path, default=HERE.parent / "figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    (HERE / "results").mkdir(exist_ok=True)
    table = InputTable(args.input)
    specifications = (
        ("li7_gluon_linear_octupoles_prd.pdf", gluon_linearity),
        ("li7_number_octupoles.pdf", combined_number),
    )
    figure_metadata = []
    metadata = {"Title": "Lithium-7 octupole TMD model figures",
                "Subject": "Direct native-scale model values; nuclear-width sensitivity",
                "Keywords": "TMD, lithium-7, spin 3/2, octupole"}
    with PdfPages(HERE / "results" / "new_octupole_figures.pdf", metadata=metadata) as combined:
        for filename, builder in specifications:
            fig = builder(table)
            # Do not use bbox_inches='tight': exact 6.8-inch width is intentional.
            fig.savefig(args.output / filename, metadata=metadata)
            combined.savefig(fig)
            width, height = fig.get_size_inches()
            assert width == 6.8
            figure_metadata.append({"filename": filename, "width_inches": width,
                                    "height_inches": height})
            plt.close(fig)
    out_csv = HERE / "results" / "plotted_points.csv"
    with out_csv.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table.plot_points[0]))
        writer.writeheader()
        writer.writerows(table.plot_points)
    zero_changes = [r["max_declared_zero_roundoff_removed"] for r in table.curves]
    validation = {
        "input_file": args.input.name,
        "input_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
        "input_rows": len(table.rows),
        "input_distinct_momenta": len(table.ks),
        "input_xbar": 0.30,
        "plotted_panel_count": len(table.bands),
        "plotted_curve_count": len(table.curves),
        "plotted_point_records": len(table.plot_points),
        "source_coefficient_evaluations_changed": 0,
        "nonzero_ordinate_max_absolute_difference": 0.0,
        "all_line_arrays_match_input_masks_and_zero_statuses_exactly": True,
        "declared_zero_max_roundoff_set_to_zero": max(zero_changes, default=0.0),
        "structural_zero_policy": "Display documented selection zeros as exact zero; retain raw values in input and plotted_points.csv",
        "mask_policy": "Rejected points are NaN and remain gaps; no interpolation or smoothing",
        "coupling_units": "GeV^2",
        "widths_GeV": list(WIDTHS),
        "band_statistical_coverage": None,
        "figures": figure_metadata,
        "curves": table.curves,
        "bands": table.bands,
    }
    (HERE / "results" / "plot_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    print(f"Wrote {len(specifications)} vector PDFs and results/new_octupole_figures.pdf in {args.output}")
    print(f"Verified {len(table.curves)} plotted curves against direct input values and masks.")


if __name__ == "__main__":
    main()
