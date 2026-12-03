"""One-factor sensitivity at representative direct points, including a node and the high-rank threshold."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
from nuclear_model.spin import projector
from phase2.convolution import Spectator, direct, weighted
from phase2.production import MODEL
from .dense_prd import Gluon

POINTS = [
    ("quark", 0.30, 0.002, 0.11, "small-k unresolved fourth harmonic"),
    ("quark", 0.30, 0.002 + 0.998 / 60, 0.11, "first resolved u fourth harmonic"),
    ("quark", 0.30, 0.45, 0.11, "archive overlap"),
    ("quark", 0.30, 1.0, 0.13, "outer width envelope"),
    ("gluon", 0.30, 0.002 + 0.998 * 11 / 60, 0.11, "before helicity zero"),
    ("gluon", 0.30, 0.2016, 0.11, "after helicity zero"),
    ("gluon", 0.05, 0.80, 0.11, "fixed-k boundary"),
    ("gluon", 0.45, 1.0, 0.11, "outer momentum and x boundary"),
    ("gluon", 0.30, 0.45, 0.09, "narrow width envelope"),
]


def run():
    for species, x, k, a, reason in POINTS:
        backend = Spectator("quark") if species == "quark" else Gluon()
        model = replace(MODEL, ap=a, ass=a)

        def calc(order=(36, 24, 24), radius=1.3, cut=0.85, b=backend):
            return direct(x, k, replace(model, cutoff=cut), b, order, radius)

        ref = calc()
        w = weighted(ref, backend.flavors)
        lower = (26, 16) if species == "quark" else (28, 18)
        variations = dict(
            radial=calc((lower[0], 24, 24)),
            polar=calc((36, lower[1], 24)),
            azimuth=calc((36, 24, 16)),
            radius=calc(radius=1.55),
            cutoff=calc(cut=1.1),
        )
        if species == "gluon":
            variations["mass"] = calc(b=Gluon(72))
        errors = {
            name: abs(weighted(v, backend.flavors) - w)
            for name, v in variations.items()
        }
        e = (
            np.maximum.reduce(list(errors.values()))
            + 96 * np.finfo(float).eps * np.max(abs(ref), axis=(1, 2))[:, None]
        )
        for i, fl in enumerate(backend.flavors):
            tag = (
                "A-BCR08_tree-v1"
                if species == "quark"
                else ["R1-tree-v1", "R1-Sivers-v1"][i]
            )
            for j, l in enumerate(projector(species)[0]):
                if j and l.K != 3:
                    continue
                yield dict(
                    model=tag,
                    flavor=fl,
                    xbar=x,
                    k_GeV=k,
                    width=a,
                    label=l.id(),
                    reason=reason,
                    amplitude=w[i, j],
                    one_factor_error=e[i, j],
                    one_factor_resolved=abs(w[i, j]) > 8 * e[i, j]
                    and e[i, j] <= 0.005 * abs(w[i, j]),
                    **{
                        name: errors[name][i, j] if name in errors else ""
                        for name in (
                            "radial",
                            "polar",
                            "azimuth",
                            "radius",
                            "cutoff",
                            "mass",
                        )
                    },
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    out = p.parse_args().output
    rows = list(run())
    with out.open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
