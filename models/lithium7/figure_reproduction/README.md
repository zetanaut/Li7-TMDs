# Reproduce the six publication figures

These scripts generate six vector PDFs directly from the packaged numerical tables. The output directory `figures/` is a sibling of `figure_reproduction/`. All paths are resolved relative to the scripts, so the bundle can be moved without editing path names.

From the repository root, use a dedicated Python 3.11 plotting environment and run

```sh
python -m pip install -r models/lithium7/figure_reproduction/requirements.txt
python models/lithium7/figure_reproduction/reproduce_figures.py
```

The scripts require NumPy, Pandas and Matplotlib. They do not import repository calculation modules or evaluate the physical model. The pinned plotting environment is separate from any environment used to regenerate the model tables.

| Output under `figures/` | Contents | Plotting script |
|---|---|---|
| `li7_gluon_helicity.pdf` | Four gluon helicity octupoles on momentum and momentum-fraction slices | `plot_retained.py` |
| `li7_quark_helicity.pdf` | Four quark helicity octupoles for both valence flavors | `plot_retained.py` |
| `li7_quark_octupoles.pdf` | Seven quark helicity-flip octupoles, including the explicitly labeled down-valence selection zero | `plot_retained.py` |
| `li7_g31_high_x.pdf` | Up-valence helicity density and weighted ratio at x̄ = 0.30 and 0.60 | `../focused_g31/focused_g31.py` |
| `li7_gluon_linear_octupoles_prd.pdf` | Seven gluon linear-polarization octupoles and five rescattering-coupling scenarios | `plot_octupoles.py` |
| `li7_number_octupoles.pdf` | Octupole TMDs for unpolarized gluons and both valence-quark flavors, with three functions per species | `plot_octupoles.py` |

Each PDF has a native width of 6.8 inches. Line styles, labels and coefficient normalizations are fixed by the scripts. TMDs for unpolarized partons use `f31`, `f32` and `f33`; orbital weights are included in the plotted ordinate. The Pauli coupling `c_P` has units GeV² in the specified dipole convention.

## Numerical inputs and interpretation

`data/dense_curves.csv.gz` and `data/octupoles.csv.gz` contain the direct dense evaluations and archived reference coefficients for the retained tree figures. The plotting procedure preserves their numerical, density, source-domain and spectral acceptance conditions. The down-valence upper helicity-flip branch is a documented axial-spectator selection zero, drawn at zero within the accepted tree-density domain.

`data/octupole_x030.csv.gz` contains the 35,280 original coefficient records with target rank `K=3` and `xbar=0.30`, including every original column. The input mapping and hashes are listed in `source_manifest.json`. Nonzero accepted ordinates are unchanged, and failed display masks remain gaps. Documented structural zeros are displayed as exact zero while their original numerical projection residuals remain available in the input and generated point export. No smoothing or interpolation is applied.

The shaded regions span the three sampled common oscillator widths 0.09, 0.11 and 0.13 GeV. They describe nuclear-model sensitivity, with no statistical confidence interpretation. In the gluon odd sector, the width band is evaluated only at `c_P=+0.414 GeV²`; separate curves show coupling variation. Quark and gluon calculations retain their separate native scales. The odd-sector curves are signed single-exchange estimates.

The focused plot reads the separately packaged `focused_g31.csv` and verifies its original provenance hash. Replays write their coordinates and masks under `figure_reproduction/results/focused_g31/`. [Calculation, reference results and recomputation commands](../focused_g31/README.md)

## Generated checks

The scripts write the following products under `figure_reproduction/results/`:

- `retained_validation.json`: comparison with the archived reference coefficients and verification of the down-valence selection-zero status.
- `dense_curves_screened.csv.gz`: the retained direct table with the applied display decisions.
- `plot_validation.json`: checks of the 56 new odd-sector curves against their input ordinates, masks and structural-zero policy.
- `plotted_points.csv`: the 4,704 central-width curve-point records used in the two new figures.
- `new_octupole_figures.pdf`: a combined copy of the two new figure pages.

The retained comparison checks 817 overlapping records. These are plotting and table-consistency checks; they do not replace the model's source, convergence, moment or spectral validation. PDF creation dates and library metadata can change binary hashes across plotting runs, so numerical records and rendered output should be compared when checking reproduction.
