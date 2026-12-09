# Native nuclear-motion and helicity checks

These tables isolate longitudinal and transverse nuclear-motion effects in the native spectator model and repeat a representative up-valence helicity peak. They use the public central-Pauli implementation from the `octupole-v1` model release. The reproduction script calls the existing `phase2.convolution.direct` calculation with the configured nuclear wavefunction and integration settings.

## Run

Install the dependencies listed in `models/lithium7/requirements.txt`. From the Li7-TMDs repository root:

```sh
python models/lithium7/physical_checks/reproduce_physical_checks.py . --output-dir li7-run/physical_checks --check all
```

Use `--check motion` to run only the motion calculation or `--check peak` for the optional bounded peak check. `--check all` runs both and is the default. The script also works from another directory when given the script and repository paths. It sets its import paths, uses the repository root for the model's relative configuration, and writes to the requested output directory. The bundled expectations are under `expected/`; use a separate output directory to preserve them.

Use the repository's prescribed Python environment and pinned dependencies for reproduction. The environment used for the supplied reference tables is recorded in `provenance.json`; floating-point comparisons should allow numerical tolerance across environments.

## Nuclear-motion definitions

The motion calculation uses xbar = 7 x_A = 0.30, k_T = 0.45 GeV, common oscillator width a_p = a_s = 0.11 GeV, and radial/polar/azimuthal quadrature orders (36, 24, 24). The four cases change the constituent momentum arguments while retaining the nuclear spin-orbital density:

| CSV case | Longitudinal fraction | Transverse argument |
|---|---|---|
| `neither` | Fixed y = 1/7 (`mode="frozen"`) | k_T |
| `longitudinal_recoil` | Canonical recoil y (`mode="recoil"`) | k_T |
| `transverse` | Fixed y = 1/7 | k_T − x_N p_T |
| `both` | Canonical recoil y | k_T − x_N p_T |

Here x_N = x_A/y. The transverse argument is controlled by `transverse_recoil`. The nuclear wavefunction and quadrature choices are otherwise retained.

`expected/native_motion_ablation.csv` contains all 32 coefficients for gluons, up valence, and down valence in each case: 384 rows. `weighted` is w = c_n (k_T/M_A)^n C in GeV⁻² per unit x_A and target component; it does not include an additional x_A factor. `ratio` divides each response by the corresponding tree f00 in the same motion case. The denominator changes between cases, so use `weighted` when comparing the separate mechanisms.

The native gluon g31 benchmark is:

| Case | w(g31), GeV⁻² |
|---|---:|
| Neither | −9.93944 × 10⁻¹⁶ |
| Longitudinal recoil only | 0.0120858117913 |
| Transverse only | 0.000832294057124 |
| Both | 0.000983386085900 |

The separate contributions are not additive: the full constituent distributions depend on both arguments. With both motion effects frozen, every octupole vanishes to floating-point accuracy; the largest supplied absolute residual is about 6 × 10⁻¹⁵ GeV⁻². For this benchmark, a conservative zero criterion is abs(w) ≤ 10⁻¹² × max(abs(f00), 1 GeV⁻²). Relative error against a numerical zero is unsuitable.

This native calculation differs from the Gaussian/JAM motion study in `results/final_model/sensitivity.csv` and the constituent-input switch study in `octupole/ablation.csv`.

## Native scales and optional peak

Gluons use Q = 1.64 GeV, future WW links, and c_P = +0.414 GeV². Quarks use nominal Q² = 0.30 GeV², future links, and alpha_s = 0.30. The output includes the signed single-exchange sectors; the displayed g31 helicity coefficient belongs to the unchanged tree sector. These are unevolved native-scale model responses, without a statistical confidence interpretation.

The peak check evaluates up- and down-valence g31 at (xbar, k_T) = (0.60, 0.25 GeV), with width 0.11 GeV, for quadrature orders (36, 24, 24) and (44, 30, 32). It writes `physical_sensitivity_peak_recheck.csv` and the equivalent JSON to the requested output directory; the bundled comparison files are in `expected/`. The weighted up-valence ratio w31/f00 = (k_T/M_A) g31/f00 is −0.0339251395726 and −0.0339251395404 at the two orders, respectively. This is a TMD ratio per unit target component, not a measured asymmetry or a continuous-domain maximum.

For repeat calculations with the same inputs, compare numerical fields using tolerances rather than byte equality; rtol = 2 × 10⁻¹¹ and atol = 10⁻¹¹ are conservative for weighted coefficients and densities in the supplied records. Apply the explicit zero criterion separately. Changes of model inputs or quadrature settings should be assessed as different calculations.
