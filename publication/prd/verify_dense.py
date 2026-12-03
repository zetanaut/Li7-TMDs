"""Compare independent production to the frozen raw, screened and lower-rank data."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
KEY = ["model", "flavor", "xbar", "k_GeV", "label", "width"]


def indexed(path):
    data = pd.read_csv(path)
    data[["xbar", "k_GeV"]] = data[["xbar", "k_GeV"]].round(12)
    return data.set_index(KEY, verify_integrity=True).sort_index()


def run(output):
    frozen = indexed(ROOT / "plot_data/dense_curves_screened.csv")
    fresh = indexed(output / "run/dense_curves_screened.csv")
    raw = indexed(ROOT / "plot_data/dense_curves.csv")
    regenerated = indexed(output / "run/dense_curves.csv")
    assert len(raw) == 23400
    for frame in [raw, fresh, regenerated]:
        assert frame.index.equals(frozen.index)
    assert np.isfinite(regenerated.to_numpy()).all()
    maxima = (regenerated - raw).abs().max().to_dict()
    delta = (fresh.amplitude - frozen.amplitude).abs()
    assert (delta <= 8 * (fresh.error + frozen.error)).all()
    for flag in ["base", "tree_good", "resolved", "accepted", "_merge"]:
        assert fresh[flag].equals(frozen[flag]), flag
    # Check the ratio against the matching tree denominator, not an unrelated PDF.
    s = fresh.xs("R1-Sivers-v1", level="model")
    t = fresh.xs("R1-tree-v1", level="model")
    np.testing.assert_array_equal(s.f00, t.f00)
    np.testing.assert_allclose(s.ratio, 1000 * s.amplitude / t.f00, atol=1e-12)
    np.testing.assert_allclose(
        fresh.density,
        fresh.index.get_level_values("xbar") * fresh.amplitude / 7,
        rtol=1e-11,
        atol=1e-15,
    )
    # Received six rows include both g30 and f20. Compare every archived column.
    q = pd.read_csv(ROOT / "plot_data/quadrupole_reference.csv")
    archived = pd.read_csv(
        ROOT.parents[1] / "results/phase2_recovery/coefficients.csv", low_memory=False
    )
    cols = ["model", "flavor", "link", "label", "xbar", "k_GeV"]
    old = archived.set_index(cols, verify_integrity=True)
    reference = q.set_index(cols, verify_integrity=True)
    assert len(q) == 6
    for c in reference:
        values = old.loc[reference.index, c]
        if pd.api.types.is_numeric_dtype(q[c]):
            np.testing.assert_allclose(
                values, reference[c], rtol=2e-12, atol=1e-14, equal_nan=True
            )
        else:
            assert reference[c].equals(values)
    one = indexed(output / "one_factor.csv")
    sampled = fresh.loc[one.index]
    assert one.one_factor_resolved.equals(sampled.resolved)
    floor = pd.read_csv(output / "floor.csv")
    assert floor.archived_pass.equals(floor.extended_pass)
    # Count actual direct calls (one call returns both flavor/scenario blocks).
    unique = raw.reset_index().assign(
        species=lambda a: np.where(a.flavor == "g", "gluon", "quark")
    )
    evaluations = len(unique[["species", "xbar", "k_GeV", "width"]].drop_duplicates())
    assert evaluations == 780
    plotted = fresh.accepted & (
        fresh.index.get_level_values("label").str.contains(r"\.[gfh]\.3", regex=True)
    )
    return dict(
        records=len(fresh),
        evaluations=evaluations,
        coarse_quadrupole_helicity_rows=len(q),
        accepted=int(fresh.accepted.sum()),
        rejected=int((~fresh.accepted).sum()),
        changed_masks=0,
        maximum_absolute_difference_by_raw_column=maxima,
        maximum_accepted_octupole_xA_w_difference=float(
            (fresh.density - frozen.density)[plotted].abs().max()
        ),
        maximum_accepted_octupole_scaled_ratio_difference=float(
            (fresh.ratio - frozen.ratio)[plotted].abs().max()
        ),
        one_factor_cells=9,
        one_factor_records=len(one),
        one_factor_changed_resolution=0,
        tested_floor_decisions=len(floor),
        changed_floor_decisions=0,
        maximum_extended_peak_over_archived=float(
            (floor.extended_sample_peak / floor.archived_peak).max()
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "work",
        type=Path,
        help="Contains run/dense_curves*.csv, one_factor.csv and floor.csv",
    )
    print(json.dumps(run(parser.parse_args().work), indent=2))
