# Lithium-7 model benchmarks

This grid compares native tree inputs and the Dirac-only gluon rescattering control. The [current model](../octupole/physics.md) also includes the independent gluon Pauli interaction. The tree atlas covers all 42 cells and every octupole slot. The helicity and signed atlases show the x̄=0.30 slice. The derived table covers all six x̄ values and seven transverse momenta for each available model. The model guide identifies the source revisions and the public scientific inputs.

## Model registry

| Family | Version | Contents and link | Q (GeV) |
|---|---|---|---:|
| Primary | A-BCR08_tree-v1 | uᵥ and dᵥ, [+], link-even tree | √0.3 |
| Primary | R1-tree-v1 | Restricted gluon replica 11, WW [+,+] and [−,−] | 1.64 |
| Helicity comparison | A-PVGlue20-v1 | Full-vertex T-even gluon, [+,+]. Odd source unavailable | 1.64 |
| Helicity comparison | A-minimal_JAM22-v1 | JAM number and helicity with Gaussian width, [+] or [+,+] | 2.49622 |
| Helicity comparison | BDSSV24/NNPDF4.0 | Independent helicity and number inputs, same geometry, benchmark g₃₀ only | 2.49622 |
| Signed | A-BCR08-v1 | BCR tree plus published one-gluon odd terms at αₛ=0.3, [+] and [−] | √0.3 |
| Signed | R1-Sivers-v1 | Restricted Sivers only, both WW staples. Odd linearity unavailable | 1.64 |
| Signed | R1-Table7-v1 | Preferred restricted Sivers and linearity candidate, both WW staples | 1.64 |
| Source sensitivity | R1-Eq42-v1 | Alternate restricted linearity expression, both WW staples | 1.64 |

The signed calculations include the native even inputs at the same scale. The BCR u,d labels denote valence partons. JAM u,d denote quarks; u_v,d_v explicitly subtract antiquarks. Independent benchmark valence ratios use the difference in amplitudes divided by the difference in densities. The log does not infer valence replica intervals from separate flavor quantiles. PDF, nuclear radial, Gaussian width and source-expression variations are reported separately.

## Files and conventions

All data and figures below live in `results/final_model/`. The tables use the native constituent inputs, one-body convolution and numerical masks recorded in the [model provenance](../models/lithium7/model_provenance.json).

- **benchmark_octupoles.csv** supplies 14 slots × 3 primary species at x̄=0.30 and k=0.45 GeV. **benchmark_check.json** records a comparison to all 168 rows of the supplied benchmark and all 20 model/flavor groups of the supplied coverage table. Coverage's passing rows count the original combined cell mask. Numerical numerator resolution is a separate condition.
- **octupoles.csv** contains the full plot data and derived diagnostic. Every original field, including `raw_C`, `weighted`, `error`, `status`, `denominator_valid` and `display_ratio`, is copied verbatim. Each source row retains its `link`. For BCR past-staple rows read `plot_link`, `link_amplitude` and `signed_ratio_to_tree`. These apply exact staple parity to both the numerator and its matched link-even tree denominator. The archived future value stays in `weighted`. A direct past-staple nuclear evaluation at the benchmark verifies every BCR octupole. Restricted gluon staples were independently integrated in the parent.
- **Normalization.** The physical weighted coefficient is cₙ(k/M_A)ⁿ C in GeV⁻² per unit x_A and target multipole. The convolution uses x_N=x_A/y with x̄=7x_A and measure 1/y. `f00_positive_resolved` requires finite f₀₀>8e₀ and f₀₀>0, with e₀ from the matching rank-zero row. Every signed ratio uses the tree of its own model at identical flavor, scale, kinematics and staple. Equality of the two denominators is tested against eight times their summed integration errors.
- **Spectral and fit screens.** The constituent flag allows at most 1% density weight in matrices with minimum eigenvalue below the archived tolerance. The nuclear flag compares the minimum eigenvalue to −8 times the integration error in the matrix norm. The JAM valence difference instead carries both constituent masks and has no separate joint-matrix eigenvalue. `source_fit_screen` uses the supplied outside-fit fraction ≤1% for PVGlue and the restricted models (x_N in [0.001,0.7]). For BCR the source is defined on 0<x_N<1 and convolution enforces that support. An empirical BCR fit-coverage fraction is unavailable. `native_domain_only` admits an explicitly native-model diagnostic and conveys no empirical fit certification. JAM has no archived outside-fit fraction in these rows. Its original production mask is retained.
- **Resolution and tails.** Resolved amplitudes require |w|>8e and e≤0.005|w|. Errors are absolute numerical errors in weighted units. The derived ratio display also requires f₀₀≥1% of the maximum among the seven momenta at that same x̄, model, flavor and link. This additional presentation cut prevents negligible denominators from setting the displayed scale. All original fields remain available for other display choices. `accepted_model_ratio` requires the archived combined mask. `signed_ratio_to_tree` allows a spectral failure while requiring a resolved, positive tree density, supported source domain and a resolved numerator or proven structural zero. It is dimensionless. Signed amplitudes have no probability or event-rate interpretation.
- **Status.** `structural_zero` has an angular selection proof. `zero_input_tree` and `omitted_constituent_input` specify absent model terms. `unavailable_source_reproduction` and `unavailable_linearity` retain blanks. `below_resolution` and `quadrature_limited` retain the extracted magnitude and error with an empty ratio. The zero-valued model amplitude for a proven zero is distinguished from the original floating-point residual in `weighted`. `final_status` adds the minimal g₃₃ selection and the explicit BCR odd tree input labels. All original statuses remain in `status`.
- **positivity_scan.csv** and **positivity_summary.csv** give both links for λ=0,0.001,0.01,0.1,0.3,1. The source joint ordering and Dirac/Stokes conventions are inherited from recovery/checks.py. The tree null space contains eigenvectors with |eᵢ|≤10⁻¹² max|e|. We diagonalize the odd term restricted to this subspace, verify Hermiticity and store all four eigenvalues of the full interpolation. A positive nuclear matrix can follow integration over nonpositive constituent matrices. Higher-order completion of either source remains open.
- **native_moments.csv** integrates the actual x_A-dependent native distributions. Shifting k to intrinsic transverse momentum permits exact azimuth averaging. The remaining π d|l_T|² integral covers [0,∞) by rational mapping and supplies BCR g₁L and trace-inclusive h₁. We project the p-shell response with the established Cartesian projector, convolve at each x_A, then integrate over the complete support of the regulated recoil model. The table records the x̄>1 share, an interior collinear value, two central orders and a larger radial/longitudinal cutoff check. The largest absolute residual is 7.0×10⁻⁹. The parent finite-window JAM check and canonical products of constituent and spectral moments are separately labeled in the summary and parent data.
- **identities.json**, **helicity_benchmark.csv**, **sensitivity.csv** and **validation.json** provide normalization checks, matched PDF comparisons, plot data and hashes of frozen numerical inputs.

## Reproduction

Use the repository environment with its pinned scientific Python dependencies. Run from the repository root. The two reference CSVs are included in models/lithium7/reference_data/. The final formal run writes its evidence outside the checkout.

```sh
export PYTHONPATH=src:.
python -m final_model.tables
python -m final_model.comparison
python -m final_model.positivity
python -m final_model.moments
python -m final_model.check_benchmarks models/lithium7/reference_data
python -m final_model.figures
python -m final_model.validate
python scripts/run_validation.py --profile full --output-root /path/to/fresh/final-validation
```

## Sources and remaining limits

The canonical one-body calculation assumes a spin-carrying p-shell proton, scalar spectators, charge symmetry and the archived recoil prescription. The moment check assumes a vanishing sea in the native valence model. The analytic g₃₃ zero is limited to the pure longitudinal minimal helicity input. The native scales, absent quark sea input, single restricted replica, unresolved full-vertex odd source, unconfirmed Table 7 choice and unmatched deuteron normalization delimit the claims. The status table and signed data retain the observed failures.

The analytic source registry, versioned PDF inputs and hashes are in the source revision under `phase2/INPUTS.md`, `results/phase2/provenance.json` and `results/phase2_recovery/provenance.json`. The published restricted Eq. (42)/Table 7 discrepancy is documented in `recovery/SOURCE_ISSUE.md`. [Quark spectator model](https://arxiv.org/abs/0807.0323) · [T-even gluon spectator model](https://doi.org/10.1140/epjc/s10052-020-8327-6) · [WW one-loop gluon model](https://doi.org/10.1140/epjc/s10052-024-12927-y) · [Spin-one deuteron calculation](https://doi.org/10.1103/h3ym-dkr1)
