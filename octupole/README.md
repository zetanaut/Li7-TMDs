# Central Pauli rescattering in polarized lithium-7

The single-exchange model adds an independent Pauli coupling at the gluon spectator rescattering vertex. The emission vertex keeps the restricted replica-11 fit. The quark calculation uses the BCR08 valence inputs. At seven anchor cells, all fourteen gluon and up-valence octupoles resolve for the nonzero benchmark couplings. Down valence has thirteen resolved coefficients and one structural zero. The future and past staples are both tabulated.

[Model derivation, normalization and spectral limits](physics.md) · [Benchmark coefficients](benchmarks/dense.csv) · [Numerical coverage](benchmarks/dense_validation.json)

## Publication figures and nuclear motion

From the repository root, install `models/lithium7/figure_reproduction/requirements.txt` in a separate plotting environment, then run

```sh
python models/lithium7/figure_reproduction/reproduce_figures.py
```

In the Python 3.11 model environment, install `models/lithium7/requirements.txt` and run

```sh
python models/lithium7/physical_checks/reproduce_physical_checks.py . --output-dir li7-run/physical_checks --check all
```

The figure command reads the three general plotting tables and the 780-cell focused up-valence table. It redraws all six figures without running the convolution. The physical check evaluates the four nuclear-motion settings and repeats the sampled helicity peak at two quadrature orders. [Publication figures and reproduction archive](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

## Numerical tables and historical atlases

The [versioned model release](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1) includes:

| Asset | Contents |
|---|---|
| [Coefficient table](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/coefficients.csv.gz) | 466,560 rows. Each includes both staples, raw future coefficient, weighted responses, numerical error and display flags. |
| [Ratio table](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/ratios.csv.gz) and [cell screens](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/cells.csv.gz) | Tree-normalized responses, source-domain and spectral checks. Match rows by fraction, momentum, width, flavor, scenario and coefficient where applicable. |
| [Historical three-page plots](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/octupole_figures.pdf) and [96-page atlas](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/full_atlas.pdf) | Three pages of gluon linear-polarization and parton-number octupoles, plus six direct slices for each of the 32 coefficients per flavor. |
| [Full numerical dataset](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1/li7-octupole-data.zip) | Includes the tables above, 972 quadrature files, 42 individual octupole figures, joint matrices, eigenvalue scans, source comparisons, ablations and transverse integrals. Extract at the repository root when using the plotting and table-verification commands below. |

[SHA-256 checksums of the release assets](release-sha256.txt)

## Reproduce the model

From the root of the repository, install the pinned Python 3.11 dependencies. The first group of commands checks the Dirac and Pauli traces and recalculates all 2,016 anchor rows against the stored benchmark.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r models/lithium7/requirements.txt
export PYTHONPATH=src:.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p octupole/logs
python derive_trace.py > octupole/logs/trace_polynomials.txt
diff octupole/benchmarks/trace_polynomials.txt octupole/logs/trace_polynomials.txt
python validate_extension.py
python run_extension.py --anchors-only --output octupole/anchors
python octupole/check_extension.py
```

To regenerate all six slices and diagnostics from source, start from a fresh checkout. The dense calculation resumes previously completed quadrature files in `octupole/grid/`.

```sh
python octupole/source_comparison.py
python octupole/expansion.py
python octupole/independent.py
python octupole/studies.py
python octupole/dense_grid.py --workers 5
python octupole/density.py
python octupole/export.py
python octupole/verify_tables.py
python octupole/figures.py
```

With the full numerical dataset extracted, only the final two commands are needed to verify the tables and rebuild the figures. For the primitive grid, the axes of `w` are quadrature setting, HO width, primitive block and coefficient in projector order. The widths are 0.09, 0.11 and 0.13 GeV. The gluon blocks are tree, tree plus Dirac interference, unit Pauli interference, and the signed positive benchmark. The unit block is evaluated at a central Pauli coupling of 1 GeV² and scales by the numerical coupling in GeV². The quark blocks are up and down tree, followed by up and down signed.

## Integration and screens

Each of the three fixed-fraction slices has 84 direct momentum samples from 0.002 to 1 GeV including the specified fixed momenta. Each of the three fixed-momentum slices has 81 direct fraction samples from 0.05 to 0.45. There are 486 distinct pairs after intersections. All three HO widths use the same nodes and independent radial weights for the p and s shells.

| Setting | Radial, polar, azimuth orders | Mass, Feynman orders (gluon) | Radial and longitudinal cutoffs (GeV) |
|---|---|---|---|
| Central | 36, 24, 24 | 48, 24 | 1.30, 0.85 |
| Combined 1 | 44, 30, 32 | 72, 40 | 1.30, 0.85 |
| Combined 2 | 36, 24, 24 | 72, 40 | 1.55, 1.10 |

The numerical error is the largest absolute change plus a floating-point floor scaled to the tree denominator and coefficient vector. At the three one-factor cells the central-width error also includes the individual parameter changes. Resolution requires both `abs(w) > 8*error` and `error <= .005*abs(w)`. A documented structural zero is checked against the absolute error and classified separately. Every raw projection remains available. Nuclear density acceptance requires a positive, resolved tree denominator. For gluons the largest fraction outside the native fit interval across the three settings must be at most 1%. The BCR input carries its native-domain label.

The ratio display requires at least 1% of the same-flavor, same-width tree peak sampled at fixed fraction, including dedicated zero- and small-momentum probes. The density figures use the same mask. For a tree curve the source negative-density fraction must also be at most 1% and the nuclear minimum eigenvalue must exceed minus eight times the matrix error. For single-exchange estimates, spectral flags remain available independently. The HO envelope spans the three accepted width values at a single coupling. Each coupling scenario has its own central-width line. A blank ratio or curve gap preserves the screen outcome. All finite raw ratios are retained, including those outside the display domain.
