# Lithium-7 model and reproduction

The lithium-7 calculation convolves a harmonic-oscillator shell-model density with native spectator-model TMDs for valence quarks and gluons. A proton in the p shell carries the nuclear polarization. The valence sector uses the Bacchetta–Conti–Radici (BCR) model. The gluon sector uses restricted Weizsäcker–Williams (WW) spectator emission and an independent Pauli coupling at the rescattering vertex. [Plots and benchmarks](../../docs/li7-model.md) · [Spin conventions](../../technical-companion/README.md) · [Model derivation](../../octupole/physics.md)

## Single-exchange octupole model

The independent Pauli coupling generates the two upper gluon linear-polarization branches. Single-gluon exchange in the BCR valence model supplies the signed octupoles for unpolarized quarks. The tables cover all 32 coefficients per flavor at 486 kinematic cells, with separate flags for numerical resolution and positivity. [Model, tables and figures](../../octupole/README.md) · [Versioned data release](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

The current gluon calculation uses the direct cut trace and the restricted journal Table 7 convention at zero Pauli coupling. The native BCR proton up- and down-valence integrals of 1.84313 and 0.77440 give lithium counts of 8.62699 and 9.69572. Absolute densities and the matching flavor denominators retain these nuclear weights. [Source comparisons and normalization](../../octupole/physics.md)

## TMD figures and dense tables

| Figure | Ordinate and slices |
|---|---|
| [Gluon helicity](figures/li7_gluon_helicity.pdf) | Four restricted-tree helicity amplitudes, x_A w versus k_T² and x̄ |
| [Quark helicity](figures/li7_quark_helicity.pdf) | Four valence helicity amplitudes, x_A w at x̄=0.30 |
| [Quark helicity flip](figures/li7_quark_octupoles.pdf) | Seven valence helicity-flip amplitudes, including the axial-spectator selection zero for the d fourth-order branch |
| [Focused up-valence helicity](figures/li7_g31_high_x.pdf) | x_A w31 and 100 w31/f00 versus k_T², comparing x̄ = 0.30 and 0.60 |
| [Gluon linear polarization](figures/li7_gluon_linear_octupoles_prd.pdf) | Seven linear-polarization octupoles at five rescattering couplings. |
| [Unpolarized gluons and valence quarks](figures/li7_number_octupoles.pdf) | The f31, f32 and f33 responses for gluons, up valence and down valence. |

The signed Sivers response is a separate restricted-model diagnostic.

| Control | Ordinate |
|---|---|
| [Signed gluon Sivers](figures/li7_gluon_sivers_signed.pdf) | Three future-WW responses, 1,000 w / matched tree f₀₀. All change sign on staple reversal. |

Vector PDFs and PNG previews share basenames. The two standalone theory figures retain the Born and spin-rotation conventions. The figure checksums identify the reference exports. [Raw native evaluations](plot_data/dense_curves.csv) · [Screened plot records](plot_data/dense_curves_screened.csv) · [Quadrupole and helicity checks](plot_data/quadrupole_reference.csv) · [Asset checksums](SHA256SUMS)

The density panels use x_A w in GeV⁻² with x_A=x̄/7 and w=cₙ(k_T/M_A)ⁿ C. The gluon columns fix x̄ at 0.12, 0.30 and 0.45 or k_T at 0.16, 0.45 and 0.80 GeV. At x̄=0.30 the shaded envelope uses aₛ=aₚ=0.09, 0.11, 0.13 GeV wherever all three widths pass. The width variation measures nuclear model sensitivity. A gap indicates a rejected sample. Lines join adjacent directly calculated points in the same accepted segment.

The published raw dense schema contains numerical projections from each operator used to build a curve. Only g helicity is used from the tree gluon operator and only the three f octupoles for unpolarized gluons from its Sivers extension. For channel availability, exact model zeros, original coefficient status, both staples and all 32 coefficients use the archived coarse tables below. A numerical zero in an unused dense projection carries no additional physical claim.

From the repository root, install `models/lithium7/figure_reproduction/requirements.txt` in a separate plotting environment, then run

```sh
python models/lithium7/figure_reproduction/reproduce_figures.py
```

In the Python 3.11 model environment, install `models/lithium7/requirements.txt` and run

```sh
python models/lithium7/physical_checks/reproduce_physical_checks.py . --output-dir li7-run/physical_checks --check all
```

The figure command reads the three general plotting tables and the 780-cell focused up-valence table. It redraws all six figures without running the convolution. The physical check evaluates the four nuclear-motion settings and repeats the sampled helicity peak at two quadrature orders. [Publication figures and reproduction archive](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

## Native nuclear motion

At x̄ = 0.30, k_T = 0.45 GeV and width 0.11 GeV, longitudinal recoil alone gives gluon w(g31) = 0.0120858117913 GeV⁻². Shifting the transverse argument alone gives 0.000832294057124 GeV⁻². Applying both gives 0.000983386085900 GeV⁻². Freezing both leaves a residual of −9.94 × 10⁻¹⁶ GeV⁻². All four calculations use the same nuclear spin-orbital density. Recoil changes the sampled longitudinal fraction, while transverse motion shifts the parton momentum by −x_N p_T. The responses are per unit target component and do not add linearly. Their tree denominators also vary. The separate peak check gives the weighted ratio $w_{31}/f_{00}=(k_T/M_A)g_{31}/f_{00}=-0.03392514$ at the original sampled point (0.60, 0.25 GeV). The general fraction slices extend through x̄ = 0.45. The focused x̄ = 0.60 slice reaches approximately −3.41% near 0.23 GeV. [Switch definitions and comparison tolerances](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7/physical_checks) · [384 native-motion coefficients](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/physical_checks/expected/native_motion_ablation.csv)

## Restricted-model inputs and coarse data

| Use | Model | Scale and staple |
|---|---|---|
| Primary valence u, d | A-BCR08_tree-v1 | Q=√0.30 GeV, future/past quark |
| Primary gluon | R1-tree-v1 | Q=1.64 GeV, WW [+,+]/[−,−], restricted replica 11 |
| Helicity comparison | A-minimal_JAM22-v1 and BDSSV24/NNPDF4.0 | Q ≈ 2.50 GeV, β=0.25 GeV², full flavors and separate valence differences |
| Main signed diagnostic | R1-Sivers-v1 | WW, matching restricted tree denominator |
| Secondary | A-PVGlue20-v1 (even), A-BCR08-v1, R1-Table7-v1, R1-Eq42-v1 | Native scales; the two linearity expressions are a source sensitivity |

The Gaussian mechanism comparison uses the full u and d distributions, whereas the spectator-model curves use valence u and d. In the Gaussian benchmark table, rows labeled u and d give the full flavors. The additional u_v and d_v rows subtract the antiquark in both the helicity numerator and the unpolarized denominator. JAM supplies one PDF input. The independent comparison pairs BDSSV24 polarized PDFs with NNPDF4.0 unpolarized PDFs. The Gaussian transverse width is 0.25 GeV² at Q ≈ 2.50 GeV (tabulated grid scale 2.49622 GeV). [Benchmark rows](../../results/final_model/helicity_benchmark.csv)

On the original coarse grid, the largest helicity ratios by absolute value were −3.39% for up-valence $w_{31}/f_{00}$ at (0.60, 0.25 GeV), +0.658% for down-valence $g_{30}/f_{00}$ at (0.60, 0.02 GeV), and −0.762% for gluon $g_{30}/f_{00}$ at (0.45, 0.02 GeV). Coordinates are (x̄, k_T). The last two points lie at the lower k_T boundary of that coarse grid. At (0.30, 0.45 GeV), the gluon ratio is positive, +0.0725531%.

The native quark and gluon models are calculated at different scales. The source and normalization registry is in [phase2/INPUTS.md](../../phase2/INPUTS.md). The [32-slot table](../../results/phase2_recovery/coefficients.csv) contains the raw coefficient, physical weighted harmonic, f00, resolved ratio, absolute integration error, resolution status and spectral/coverage flags. Use `export_coefficients` below for both staples. Its `audit_link` identifies the orientation on which the archived matrix audit was performed. Restricted-model signed ratios and selection labels are in the [derived 14-slot table](../../results/final_model/octupoles.csv). See the [benchmark interpretation](../../final_model/SCIENTIFIC_SUMMARY.md) and [spin-one comparison](deuteron.md).

## Reproduction from the repository root

Install Python 3.11 and the pinned CPU dependencies. The native smoke check needs no fitted PDF grid. It directly convolves 32 coefficients per parton, compares with the archived rows using their reported errors, and prints the lower-rank and octupole benchmark.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r models/lithium7/requirements.txt
export PYTHONPATH=src:.
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m models.lithium7.check_native
python -m models.lithium7.export_coefficients all_links.csv
```

For the earlier production chain use a separate checkout. The stages below write into the conventional results directories. Spectator calculations implement the published radial functions in phase2/native.py and recovery/model.py. Building the original phase2 tables from zero also needs the JAM inputs. The acquisition instructions, exact revisions, LHAPDF stage and generation commands are in [phase2/REPRODUCE.md](../../phase2/REPRODUCE.md). Pinned external-grid input checksums are in [the nuclear manifest](../../results/nuclear_model/distributions/manifest.json) and [the independent-fit hash list](../../results/phase2/independent_input_sha256.json). Commercial or other downstream reuse of third-party data is governed by its source terms. Repository code is covered by the [repository license](../../LICENSE).

After phase2.report, run the restricted, final-model and validation stages in order. The first two production commands can also start directly from the committed phase2/coefficients.csv.gz and the included native sources. The plotting functions for earlier stages are separate from the publication figures.

```sh
mkdir -p results/phase2_recovery results/final_model
python -m recovery.checks
python -m recovery.trace
python -m recovery.produce --smoke
python -m recovery.produce
python -m recovery.validate
python -m recovery.tables
python -m final_model.tables
python -m final_model.comparison
python -m final_model.positivity
python -m final_model.moments
python -m final_model.check_benchmarks models/lithium7/reference_data
python -m final_model.validate
python -m phase2.validate
python -c 'from nuclear_model.checks import checks; print(checks())'
python scripts/run_validation.py --profile full --output-root ../formal-evidence
```

The full-support native valence moments reach an absolute residual of about 7×10⁻⁹, including the region x̄>1. At x̄=0.30 and k=0.45 GeV the signed gluon Sivers source fails the constituent positivity screen. Its ratio measures a signed finite-order response relative to its own positive tree f00. The restricted fit supplies only one fitted replica. Nuclear width sensitivity and numerical convergence are separate quantities.

## Dense physics run, screening and plots

Run these commands from the repository root with the environment above. They write the regenerated products to a separate directory. `all` runs the central slices, their width variations and near-zero fixed-k normalization points in reference order. Individual batches can also be run with `central`, `width` and `nearzero`. The combined driver preserves a single CSV header. The central gluon backend selects the tree and Sivers blocks directly from recovery.model.Restricted. All phase2 and recovery physics modules used by the publication driver come from the integrated repository.

```sh
export PYTHONPATH=src:. OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export SOURCE_DATE_EPOCH=0
mkdir -p li7-run/run li7-run/figures
python -m models.lithium7.dense li7-run/run/dense_curves.csv all --workers 4
python models/lithium7/scripts/plot_dense.py --data li7-run/run --out li7-run/figures
python -m models.lithium7.convergence li7-run/one_factor.csv
python -m models.lithium7.check_floor li7-run/floor.csv
python -m models.lithium7.verify_dense li7-run
(cd models/lithium7 && shasum -a 256 -c SHA256SUMS)
```

The 780 direct evaluations (four CPU workers, 76 seconds in the integration environment) yield 23,400 rows. Reserve about 30 MB for tables, diagnostic CSVs and figures, plus the Python environment. Each cell compares the 36×24×24 integration with 44×30×32 and with the extended cutoff/range, including a 48-to-72 mass-order change for gluons. Nine representative cells additionally vary individual integration settings, including the node near k_T=0.20 GeV and the small fourth harmonic. Their 270 projected records retain the combined-refinement resolution decisions. [One-factor variations](validation/one_factor.csv)

Screening requires f₀₀>8e₀ and at least 1% of the sampled peak density. Resolved numerators exceed 8e with relative numerical error at most 0.5%. Tree panels enforce both spectral screens and the gluon fit-domain screen. The signed Sivers panels retain the fit and density screens and normalize to the verified matching tree f₀₀. Original overlapping masks apply at the central width. Adding k_T=0 and eight additional density probes increased the largest sampled peak by 26.5%, with the same floor decision at all 192 fixed-k points. [Density-floor checks](validation/floor.csv)

The independently regenerated run passed all 817 overlapping coarse-amplitude comparisons and reproduced every dense eligibility flag (12,147 accepted and 11,253 rejected records across all exported labels). All six supplied quadrupole/helicity reference rows matched the lower-rank archive within CSV rounding. Over accepted octupoles, the largest difference in x_A w was 5.1×10⁻¹⁶ GeV⁻² and the largest difference in 1,000 w/f₀₀ was 1.6×10⁻¹³. The published figure exports identify Matplotlib 3.10.8; the plotting requirements reproduce that rendering environment. Font rasterization and PDF metadata can change file hashes. The checksum manifest identifies the reference plots. [Numerical comparison](validation/dense.json)

The numerical figures use the BCR quark source and the restricted WW gluon source credited in the model registry. The frozen single-replica gluon curves have no parameter-ensemble uncertainty band. The separate finite-order linearity ambiguity concerns the secondary scenarios. [BCR](https://arxiv.org/abs/0807.0323) · [T-even gluon model](https://doi.org/10.1140/epjc/s10052-020-8327-6) · [WW odd gluon source](https://doi.org/10.1140/epjc/s10052-024-12927-y)
