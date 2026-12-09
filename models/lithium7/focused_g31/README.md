# Up-valence octupole response in lithium-7

This calculation compares the up-valence quark octupole `quark.g.31[1]` at nuclear momentum fractions `xbar = 0.30` and `0.60`. It directly evaluates the existing lithium-7 convolution and Bacchetta–Conti–Radici (BCR) tree quark input from [Li7-TMDs](https://github.com/zetanaut/Li7-TMDs). The model, spin conventions, recoil prescription, and constituent normalization are unchanged.

The figure shows two complementary quantities:

\[
w_{31}^{u_v}=\frac{k_T}{M_A}g_{31}^{u_v},\qquad
x_A=\frac{\bar x}{7},\qquad
R_{31}^{u_v}=100\frac{w_{31}^{u_v}}{f_{00}^{u_v}}.
\]

The left panel displays `x_A w31` in GeV^-2; the right panel displays `R31` in percent. Both use the corresponding whole-nucleus, same-flavor tree density. The native quark input scale is the nominal `Q0^2 = 0.30 GeV^2` used in the existing calculation. The percentages are model ratios per unit target octupole component. Observable asymmetries additionally require the relevant cross section, target polarization, and kinematic factors.

## Reproduce the calculation

From the repository root, regenerate all six figures in the [plotting environment](../figure_reproduction/README.md). The figure driver copies the focused table and its provenance to a work directory before drawing it.

```sh
python models/lithium7/figure_reproduction/reproduce_figures.py
```

For an independent focused plot, use a new output directory.

```sh
mkdir -p li7-run/focused_plot
cp models/lithium7/focused_g31/reference_data/{focused_g31.csv,provenance.json} li7-run/focused_plot/
python models/lithium7/focused_g31/focused_g31.py --output-dir li7-run/focused_plot --plot-only
```

The original 780-cell calculation used Python 3.12.16 and the versions in `requirements.txt`. Install these in a separate environment to recompute the table, validate it and draw both panels.

```sh
python -m pip install -r models/lithium7/focused_g31/requirements.txt
python models/lithium7/focused_g31/focused_g31.py --repo-root . --output-dir li7-run/focused_g31 --workers 4
```

Use `--compute-only` for the table and numerical checks alone. Interrupted calculations resume from a per-cell cache keyed to numerical sources, runtime and settings.

## Width dependence and numerical controls

The central curves use equal nuclear oscillator widths `a_s = a_p = 0.11 GeV`. The shaded regions span the three calculations with equal widths `0.09`, `0.11`, and `0.13 GeV`. Each ratio uses its own width-specific denominator. These regions describe nuclear-width dependence; they are not statistical confidence intervals and do not include fitted constituent-parameter covariance or scale evolution.

Every point uses the existing central quadrature `(36, 24, 24)` and two checks: a refined quadrature `(44, 30, 32)`, and an increased integration range and nuclear cutoff. The numerical sensitivities of the weighted response, denominator, and joint density matrix are retained separately from the width dependence.

The displayed nonzero coefficients satisfy the existing numerical criteria:

- A positive denominator resolved above eight times its numerical sensitivity.
- A denominator at least 1% of the sampled maximum for the same momentum fraction and nuclear width.
- A constituent negative-density fraction no greater than 1%.
- A nuclear joint-density minimum eigenvalue compatible with positivity within eight times the matrix sensitivity.
- A weighted coefficient resolved above eight times its sensitivity, with relative sensitivity no greater than 0.5%.

The weighted rank-one response has a kinematic zero at zero transverse momentum. The script checks the direct residual before displaying that endpoint as zero. Other unresolved values remain gaps. Width bands are drawn only where all three widths pass the applicable criteria.

The constituent support is the quark model's `0 < x_N < 1` interval. The empirical constituent interval used for the separate gluon input has no role in accepting these quark curves.

## Reading the high-x feature

The original reference point is `xbar = 0.60`, `k_T = 0.25 GeV`, and width `0.11 GeV`. Its accepted ratio is approximately `-3.39%`. The dense calculation resolves the neighborhood of this point and reports the largest accepted magnitude on each calculated slice. Such extrema are properties of the sampled, finite model domain. They are not global bounds or experimentally measured asymmetries.

At the original reference momentum, the corresponding `xbar = 0.30` response has the opposite sign. Comparing the absolute weighted responses alongside their ratios makes the role of the unpolarized denominator explicit.

### Results in the supplied figure

All entries below use the central nuclear width of `0.11 GeV`.

| xbar | k_T [GeV] | x_A w31 [GeV^-2] | 100 w31/f00 [%] | Interpretation |
|---:|---:|---:|---:|---|
| 0.30 | 0.2500 | +0.0146540 | +0.327269 | Comparison at the original reference momentum |
| 0.60 | 0.2500 | -0.0320319 | -3.392514 | Reproduced original high-x reference |
| 0.60 | 0.2333 | -0.0339367 | -3.410624 | Largest accepted magnitude on the new central-width high-x slice |

The high-x central ratio has magnitude at least 3% at 22 directly evaluated momenta from `0.1583` through `0.3200 GeV`. Its negative minimum therefore belongs to a resolved neighborhood. At the new sampled minimum, the unpolarized denominator is approximately 67.7% of its sampled same-slice maximum. The high-x response crosses zero at larger transverse momentum and has a positive tail, which is retained in the figure.

All 780 cells pass the display criteria, including six checked kinematic zeros. All 14 central-width overlaps with the archive pass; the largest absolute difference in the weighted response is `1.78e-15 GeV^-2`. The independently archived central and refined high-x benchmarks also agree. The full numerical calculation took about 43 seconds with six workers in the tested environment; runtime depends on the machine and numerical libraries.

## Reproducibility records

The output includes the numerical table, the precise values supplied to the plotting functions, a vector PDF, a high-resolution PNG, and machine-readable provenance and validation records. The provenance identifies the model sources, calculation settings, dependency versions, and input hashes. These records preserve reproducibility without placing revision identifiers in the scientific figure.

The validation compares overlapping points with the archived calculation, checks the independent high-x reference value, verifies the zero-momentum endpoint, and checks that the plotted ordinates and masks agree with the numerical table. Raw responses and convergence sensitivities remain available for rejected points.

| File | Contents |
|---|---|
| `focused_g31.py` | Complete calculation, validation, cache, and plotting entry point |
| `requirements.txt` | Tested Python dependency versions |
| `../figures/li7_g31_high_x.pdf` | Vector figure for publication |
| `../figures/li7_g31_high_x.png` | Figure preview |
| `reference_data/focused_g31.csv` | All 780 cells, raw quantities, errors, and acceptance flags |
| `reference_data/plotted_points.csv` | The central curve coordinates and width-band endpoints |
| `reference_data/validation.json` | Numerical comparisons, source checks, and sampled extrema |
| `reference_data/plot_validation.json` | Agreement between plotted coordinates, masks, and supplied arrays |
| `reference_data/provenance.json` | Numerical source hashes, configuration, runtime, and table checksum |
| [Model checksums](../SHA256SUMS) | Checksums of the integrated source, numerical inputs and figures |

The transient per-point cache is excluded from the package. A fresh numerical run creates it automatically. The saved numerical table is sufficient for `--plot-only`.

## Suggested figure caption

Up-valence quark octupole response in lithium-7 at `xbar = 0.30` and `0.60`, evaluated with the spectator-model tree quark input at nominal `Q0^2 = 0.30 GeV^2`. The left panel shows `x_A w31`, where `w31 = (k_T/M_A) g31` and `x_A = xbar/7`; the right panel shows `100 w31/f00`. Central curves use equal nuclear oscillator widths of `0.11 GeV`, and the shaded regions span widths of `0.09`, `0.11`, and `0.13 GeV`. The curves connect direct dense evaluations satisfying the numerical and positivity criteria described in the calculation. The shaded regions describe nuclear-width dependence. The ratios are quoted per unit target octupole component.
