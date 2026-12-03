"""Dense direct numerical convolutions of archived native models. No interpolation."""

from pathlib import Path
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import csv
import argparse
from phase2.convolution import direct, weighted, Spectator
from recovery.model import Restricted
from phase2.production import MODEL
from nuclear_model.spin import projector, joint


class Gluon(Restricted):
    """Project the existing recovery backend onto its tree and Sivers blocks."""

    flavors = ("g", "g")
    swap = [0, 1]

    def __call__(self, x, z, model, link):
        return super().__call__(x, z, model, link)[:, :2]


def task(arg):
    sp, x, k, width = arg
    b = Spectator("quark", 0.0) if sp == "quark" else Gluon()
    rows = []
    m = replace(MODEL, ap=width, ass=width)

    def calc(o=(36, 24, 24), rm=1.3, cut=0.85, backend=b, audit=False):
        return direct(x, k, replace(m, cutoff=cut), backend, o, rm, audit=audit)

    ref = calc()
    w = weighted(ref, b.flavors)
    # Two combined independent refinements at every point; not the original one-factor-at-a-time envelope.
    others = [
        calc((44, 30, 32)),
        calc(rm=1.55, cut=1.1, backend=Gluon(72) if sp == "gluon" else b),
    ]
    ro = 96 * np.finfo(float).eps * np.max(abs(ref), axis=(1, 2))
    e = np.max([abs(weighted(v, b.flavors) - w) for v in others], axis=0) + ro[:, None]
    me = (
        np.max(
            [np.linalg.norm(joint(v - ref, sp), ord=2, axis=(-2, -1)) for v in others],
            axis=0,
        )
        + ro
    )
    eig = np.linalg.eigvalsh(joint(ref, sp))[:, 0]
    _, frac = calc((24, 16, 12) if sp == "quark" else (26, 18, 16), audit=True)
    for i, fl in enumerate(b.flavors):
        tag = "A-BCR08_tree-v1" if sp == "quark" else ["R1-tree-v1", "R1-Sivers-v1"][i]
        for j, l in enumerate(projector(sp)[0]):
            if l.K != 3 and j != 0:
                continue
            rows.append(
                dict(
                    model=tag,
                    flavor=fl,
                    xbar=x,
                    k_GeV=k,
                    label=l.id(),
                    width=width,
                    amplitude=w[i, j],
                    error=e[i, j],
                    f00=w[i, 0],
                    f00_error=e[i, 0],
                    eig=eig[i],
                    matrix_error=me[i],
                    negative_fraction=frac[0, i],
                    outside_fit_fraction=frac[1, i],
                )
            )
    return rows


def jobs(mode):
    ks = np.unique(
        np.r_[np.linspace(0.002, 1.0, 61), 0.02, 0.16, 0.25, 0.45, 0.65, 0.8]
    )
    xs = np.unique(np.r_[np.linspace(0.05, 0.45, 61), 0.12, 0.2, 0.3])
    if mode == "width":
        return [
            (sp, 0.3, float(k), a)
            for sp in ("quark", "gluon")
            for a in (0.09, 0.13)
            for k in ks
        ]
    if mode == "nearzero":
        return [
            ("gluon", float(x), 0.002, 0.11) for x in xs if x not in (0.12, 0.3, 0.45)
        ]
    gluon = [("gluon", x, float(k), 0.11) for x in (0.12, 0.3, 0.45) for k in ks]
    gluon.extend(("gluon", float(x), k, 0.11) for x in xs for k in (0.16, 0.45, 0.8))
    return [("quark", 0.3, float(k), 0.11) for k in ks] + sorted(set(gluon))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "mode",
        choices=["central", "width", "nearzero", "all"],
        default="all",
        nargs="?",
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    todo = (
        jobs(args.mode)
        if args.mode != "all"
        else sum((jobs(m) for m in ("central", "width", "nearzero")), [])
    )
    from tempfile import NamedTemporaryFile

    with NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as f:
        try:
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                for i, rows in enumerate(pool.map(task, todo)):
                    if i == 0:
                        writer = csv.DictWriter(
                            f, fieldnames=rows[0], lineterminator="\n"
                        )
                        writer.writeheader()
                    writer.writerows(rows)
                    if i % 25 == 0:
                        print(i + 1, "/", len(todo), flush=True)
        except BaseException:
            Path(f.name).unlink(missing_ok=True)
            raise
    Path(f.name).replace(args.output)
    print("Completed", len(todo), "evaluations", flush=True)


if __name__ == "__main__":
    main()
