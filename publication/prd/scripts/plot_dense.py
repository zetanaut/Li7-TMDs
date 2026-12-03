"""Publication plots from directly computed dense quadrature tables. No splines.
Run from any directory; input and output paths are relative to this script.
"""

from pathlib import Path
import numpy as np, pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator, ScalarFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import argparse

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--data", type=Path, default=root / "plot_data")
parser.add_argument("--out", type=Path, default=root / "figures")
parser.add_argument(
    "--coarse", type=Path, default=root.parents[1] / "results/final_model/octupoles.csv"
)
args = parser.parse_args()
out, data = args.out, args.data
out.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(data / "dense_curves.csv")
old = pd.read_csv(args.coarse)
d = d.drop_duplicates(["model", "flavor", "xbar", "k_GeV", "label", "width"])
# Reference comparison at overlapping points. Preserve all archived rejection masks on central curves.
keys = ["model", "flavor", "xbar", "k_GeV", "label"]
prior = old[
    old.plot_link.isin(["[+]", "[+,+]"]) & old.model.isin(d.model.unique())
].copy()
for c in ["xbar", "k_GeV"]:
    d[c] = d[c].round(12)
    prior[c] = prior[c].round(12)
# f00 and amplitudes from identical central source; exact-match checks include original benchmark nodes.
merge = d[d.width == 0.11].merge(prior, on=keys, suffixes=("", "_old"))
valid = merge.amplitude_old.notna()
resid = abs(merge.loc[valid, "amplitude"] - merge.loc[valid, "amplitude_old"])
bound = 8 * (merge.loc[valid, "error"] + merge.loc[valid, "error_old"]) + 1e-10
assert (resid <= bound).all(), merge.loc[valid].loc[resid > bound, keys]
print(
    "Overlapping rows checked:",
    valid.sum(),
    "maximum absolute discrepancy:",
    resid.max(),
)
# Central lines and every band variant must pass the numerical and domain screens.
peak = d.groupby(["model", "flavor", "xbar", "width"]).f00.transform("max")
d["base"] = (
    (d.f00 > 8 * d.f00_error)
    & (d.f00 >= 0.01 * peak)
    & ((d.flavor != "g") | (d.outside_fit_fraction <= 0.01))
)
d["tree_good"] = d.base & (d.negative_fraction <= 0.01) & (d.eig >= -8 * d.matrix_error)
d["resolved"] = (abs(d.amplitude) > 8 * d.error) & (d.error <= 0.005 * abs(d.amplitude))
d["accepted"] = d.resolved & np.where(d.model == "R1-Sivers-v1", d.base, d.tree_good)
p = prior[keys + ["accepted_model_ratio", "signed_ratio_to_tree"]]
d = d.merge(p, on=keys, how="left", indicator=True)
mask = (d.width == 0.11) & (d._merge == "both")
d.loc[mask, "accepted"] &= np.where(
    d.loc[mask, "model"] == "R1-Sivers-v1",
    d.loc[mask, "signed_ratio_to_tree"].notna(),
    d.loc[mask, "accepted_model_ratio"].notna(),
)
d["density"] = d.xbar / 7 * d.amplitude
d["ratio"] = 1e3 * d.amplitude / d.f00
d.to_csv(data / "dense_curves_screened.csv", index=False)
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "legend.fontsize": 9,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.7,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.minor.size": 2,
        "ytick.minor.size": 2,
        "lines.linewidth": 1.15,
        "figure.dpi": 160,
        "savefig.facecolor": "white",
    }
)
styles = [
    dict(color="#202020", ls="-"),
    dict(color="#b52b2d", ls=(0, (5, 2.5))),
    dict(color="#2365aa", ls=(0, (1.25, 2.3))),
]
xs = [0.12, 0.30, 0.45]
ks = [0.16, 0.45, 0.80]
gtags = [f"g.3{m}[{m}]" for m in range(4)]
htags = ["h.30[1]", "h.31[0]", "h.31[2]", "h.32[1]", "h.32[3]", "h.33[2]", "h.33[4]"]
ftags = [f"f.3{m}[{m}]" for m in range(1, 4)]


def name(tag, parton):
    c, rest = tag.split(".")
    km, n = rest.split("[")
    n = int(n[:-1])
    sup = parton + (f"[{n}]" if c == "h" else "")
    return rf"{c}_{{{km}}}^{{{sup}}}"


def lab(tag, parton, quantity):
    c, rest = tag.split(".")
    km, n = rest.split("[")
    n = int(n[:-1])
    m = int(km[-1])
    fac = r"\frac{1}{2}" if c == "h" and m > 0 and n == m + 1 else ""
    p = (
        r"\frac{k_T}{M_A}"
        if n == 1
        else rf"\left(\frac{{k_T}}{{M_A}}\right)^{{{n}}}"
        if n
        else ""
    )
    return (
        "$"
        + (
            r"x_A\," + fac + p + name(tag, parton)
            if quantity == "density"
            else r"10^3 w_{" + name(tag, parton) + r"}/f_{00}^{\rm tree}"
        )
        + "$"
    )


def get(model, fl, tag):
    return d[
        (d.model == model)
        & (d.flavor == fl)
        & (d.label == ("gluon." if fl == "g" else "quark.") + tag)
    ]


def draw(ax, z, style, mode, fix, qty, band=False):
    xf, ff = ("k_GeV", "xbar") if mode == "k" else ("xbar", "k_GeV")
    z = z[np.isclose(z[ff], fix, rtol=0, atol=1e-10)]
    q = z[z.width == 0.11].sort_values(xf)
    xx = q[xf].values
    xx = xx**2 if mode == "k" else xx
    y = q[qty].where(q.accepted).values
    if band:
        p = z.pivot(index=xf, columns="width", values=qty).reindex(q[xf])
        good = z.pivot(index=xf, columns="width", values="accepted").reindex(q[xf])
        if all(a in p.columns for a in [0.09, 0.11, 0.13]):
            ok = good[[0.09, 0.11, 0.13]].fillna(False).all(axis=1).values
            low = p[[0.09, 0.11, 0.13]].min(axis=1).where(ok)
            high = p[[0.09, 0.11, 0.13]].max(axis=1).where(ok)
            ax.fill_between(
                xx, low, high, color=style["color"], alpha=0.12, linewidth=0, zorder=1
            )
    ax.plot(xx, y, **style, zorder=3)
    return np.isfinite(y).sum()


def prep(ax, right=False):
    ax.axhline(0, color=".65", lw=0.5, zorder=0)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    f = ScalarFormatter(useMathText=True)
    f.set_powerlimits((-2, 2))
    f.set_useOffset(False)
    ax.yaxis.set_major_formatter(f)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.margins(y=0.12)
    if right:
        ax.yaxis.tick_right()
        ax.yaxis.set_offset_position("right")


def save(fig, n):
    fig.savefig(out / (n + ".pdf"))
    fig.savefig(out / (n + ".png"), dpi=180)
    plt.close(fig)


def legend(fig, items, labels, y=0.965, anchor=0.5):
    fig.legend(
        [Line2D([0], [0], **s) for s in items],
        labels,
        loc="upper center",
        bbox_to_anchor=(anchor, y),
        ncol=len(labels),
        frameon=False,
        handlelength=1.65,
        columnspacing=0.65,
        handletextpad=0.35,
        fontsize=8 if anchor != 0.5 else 9,
    )


def two_slice(tags, model, qty, n):
    fig, axes = plt.subplots(
        len(tags),
        2,
        figsize=(6.8, 1.53 * len(tags) + 0.95),
        squeeze=False,
        sharex="col",
    )
    fig.subplots_adjust(
        left=0.12, right=0.89, bottom=0.09, top=0.88, wspace=0.19, hspace=0.36
    )
    fig.text(0.31, 0.99, r"Fixed $\bar{x}$", ha="center", va="top")
    fig.text(0.70, 0.99, r"Fixed $k_T$", ha="center", va="top")
    legend(fig, styles, [rf"$\bar x={x:.2f}$" for x in xs], 0.95, 0.30)
    legend(fig, styles, [rf"${k:.2f}$ GeV" for k in ks], 0.95, 0.71)
    for r, t in enumerate(tags):
        for j, mode in enumerate(["k", "x"]):
            ax = axes[r, j]
            for i, v in enumerate(xs if mode == "k" else ks):
                draw(
                    ax,
                    get(model, "g", t),
                    styles[i],
                    mode,
                    v,
                    qty,
                    band=(mode == "k" and v == 0.30 and qty == "density"),
                )
            prep(ax, j == 1)
            ax.set_title(lab(t, "g", qty), pad=3, fontsize=10.5)
            ax.set_xlim((0, 1) if mode == "k" else (0.05, 0.45))
            ax.xaxis.set_major_locator(MaxNLocator(5))
    axes[-1, 0].set_xlabel(r"$k_T^2\;[\mathrm{GeV}^2]$")
    axes[-1, 1].set_xlabel(r"$\bar x=7x_A$")
    fig.text(
        0.018,
        0.49,
        r"Weighted TMD $[\mathrm{GeV}^{-2}]$"
        if qty == "density"
        else "Dimensionless ratio",
        rotation=90,
        va="center",
    )
    save(fig, n)


def quark_grid(tags, n, qty="density"):
    rows = (len(tags) + 1) // 2
    fig, axes = plt.subplots(
        rows, 2, figsize=(6.8, 1.57 * rows + 0.65), squeeze=False, sharex=True
    )
    fig.subplots_adjust(
        left=0.12,
        right=0.89,
        bottom=0.12 if rows == 2 else 0.075,
        top=0.87 if rows == 2 else 0.925,
        wspace=0.19,
        hspace=0.36,
    )
    legend(fig, styles[:2], [r"$u_v$", r"$d_v$"], 0.99)
    for i, t in enumerate(tags):
        ax = axes.flat[i]
        for j, fl in enumerate(["u", "d"]):
            draw(
                ax,
                get("A-BCR08_tree-v1", fl, t),
                styles[j],
                "k",
                0.30,
                qty,
                band=qty == "density",
            )
        prep(ax, i % 2 == 1)
        ax.set_title(lab(t, "q", qty), pad=3, fontsize=10.5)
        ax.set_xlim(0, 1)
        ax.xaxis.set_major_locator(MaxNLocator(5))
    for i in range(len(tags), rows * 2):
        axes.flat[i].axis("off")
    for j in range(2):
        i = max(i for i in range(len(tags)) if i % 2 == j)
        axes.flat[i].tick_params(labelbottom=True)
        axes.flat[i].set_xlabel(r"$k_T^2\;[\mathrm{GeV}^2]$")
    fig.text(
        0.018,
        0.49,
        r"Weighted TMD $[\mathrm{GeV}^{-2}]$"
        if qty == "density"
        else "Dimensionless ratio",
        rotation=90,
        va="center",
    )
    save(fig, n)


two_slice(gtags, "R1-tree-v1", "density", "li7_gluon_helicity")
two_slice(ftags, "R1-Sivers-v1", "ratio", "li7_gluon_sivers_signed")
quark_grid(gtags, "li7_quark_helicity")
quark_grid(htags, "li7_quark_octupoles")
