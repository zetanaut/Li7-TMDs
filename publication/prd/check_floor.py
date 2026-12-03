"""Test fixed-k eligibility against independent transverse-density samples including k=0."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np
from phase2.convolution import direct
from phase2.production import MODEL
from .dense_prd import Gluon


def density_pair(x):
    b = Gluon()
    samples = [0.0, 0.04, 0.08, 0.12, 0.20, 0.25, 0.32, 0.60, 1.0]
    # f00 is the first scalar coordinate of the unweighted response.
    return x, [direct(x, k, MODEL, b, (36, 24, 24))[0, 0, 0] for k in samples]


def main(output):
    with (Path(__file__).parent / "plot_data/dense_curves.csv").open() as stream:
        rows = [
            r
            for r in csv.DictReader(stream)
            if r["model"] == "R1-tree-v1"
            and r["label"] == "gluon.f.00[0]"
            and float(r["width"]) == 0.11
        ]
    xs = sorted({round(float(r["xbar"]), 12) for r in rows})
    audit = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for x, values in pool.map(density_pair, xs):
            group = {
                round(float(r["k_GeV"]), 12): float(r["f00"])
                for r in rows
                if round(float(r["xbar"]), 12) == x
            }
            peak = max(group.values())
            extended = max(peak, max(values))
            for k in (0.16, 0.45, 0.80):
                audit.append(
                    dict(
                        xbar=x,
                        k_GeV=k,
                        f00=group[k],
                        f00_at_002=group[0.002],
                        f00_at_zero=values[0],
                        archived_peak=peak,
                        extended_sample_peak=extended,
                        archived_pass=group[k] >= 0.01 * peak,
                        extended_pass=group[k] >= 0.01 * extended,
                    )
                )
    with output.open("w") as stream:
        w = csv.DictWriter(stream, fieldnames=audit[0], lineterminator="\n")
        w.writeheader()
        w.writerows(audit)
    assert all(r["archived_pass"] == r["extended_pass"] for r in audit)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    main(p.parse_args().output)
