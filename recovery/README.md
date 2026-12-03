# Lithium-7 octupole model review · Phase II-R

Start with **SCIENTIFIC_SUMMARY.md**. The numerical benchmark is **results/phase2_recovery/representative.csv** and the figures are **results/phase2_recovery/octupoles.pdf**. **SOURCE_ISSUE.md** gives the two published expressions and reproducible residuals. See **pass_fail.csv** for acceptance decisions and the final validation manifest in the ZIP for the formal profile.

## Reproduction

Use the Phase II repository at base commit `8704c158cf3e993e3ba28c87ed8e88f449fb6c2c` with the source and result changes in this review. The ZIP preserves repository-relative paths. REVIEW_COMMIT.txt identifies the finished revision. Existing grids and the Phase I fixtures are available through the base commit. From the repository root, with its Python 3.11 environment, NumPy, SciPy, SymPy and Matplotlib installed, run the following. The journal digitizer additionally uses PyMuPDF and the exact publisher PDF identified in provenance.json.

```sh
export PYTHONPATH=src:.
mkdir -p results/phase2_recovery
python recovery/check_restricted_gluon.py > results/phase2_recovery/restricted_diagnostic.csv
python -m recovery.checks
python -m recovery.trace
python -m recovery.journal_figure /path/to/journal.pdf
python -m recovery.produce --smoke
python -m recovery.produce
python -m recovery.validate
python -m recovery.tables
python -m recovery.figures
python -m recovery.summary_pdf
python scripts/run_validation.py --profile full --output-root /path/to/new/validation
```

## Reading the data

The 9-point smoke report contains 6,912 rows. All are present verbatim in the 42-point grid (32,256 rows). Each supported species, scenario and link has all 32 target slots per point. The BCR files model u and d valence only. Their sea and gluon channels are unavailable. PVGlue models only g. JAM includes quarks and antiquarks separately. In jam_valence.csv, JAM qᵥ=q−q̄, errors are conservatively added and both underlying masks must pass. Its source flag is the larger of the two individual fractions. A valence difference has no joint-density positivity requirement. The independent PDF comparison at the representative cell is in independent_benchmark.csv. The original analytic all-channel fixture is preserved at the base commit.

- **weighted** is the physical coefficient cₙ(k/M_A)ⁿ C in GeV⁻², including the projector's STF constant. **raw_C** removes the displayed power and constant. The density is per unit x_A. The gluon constituent paper displays x-weighted ordinates. Nuclear convolution uses the unweighted TMD.
- **error** is absolute in weighted units. For new results it is the largest change on varying the radial, polar and azimuthal orders individually, radial endpoint, longitudinal cutoff and spectral order, plus a roundoff allowance. The acceptance criteria are |w| > 8e and e ≤ 0.005|w|. A remaining small nonzero value stays in the CSV with its measured error.
- **denominator_valid** requires a resolved f₀₀, a nuclear minimum eigenvalue ≥ −8 times the matrix error and, where applicable, ≤1% of the sampled source weight outside the fit or in negative constituent matrices. A restricted Sivers-only matrix is a projection with omitted linearity set to zero for this audit. A passing cell of a loop scenario remains a perturbative comparison. **display_ratio** is blank for failed masks or unresolved numerators. The atlas uses filled markers for accepted points and open markers for flagged signed amplitudes. Ratios for the primary inputs share the intersection of their accepted denominator domains at each flavor and k.
- **structural_zero** denotes an analytic model selection rule. **zero_input_tree** and **omitted_constituent_input** identify correlations absent in the scenario. Tree T-odd zeros are model assumptions. **unavailable_linearity** and **unavailable_source_reproduction** denote missing predictions. **below_resolution** and **quadrature_limited** describe numerical limits. Tiny floating-point residuals are retained alongside analytic-zero labels. Previous Phase II rows retain their original labels. Fit and positivity fractions are separate columns.
- The primary figures compare native scales as printed. BCR one-gluon, restricted Sivers, Eq. 42 and Table 7 results are signed diagnostics. Empirical parameter bands for the restricted fit would require its fitted replica ensemble.

## Projectors and selection rules

For the WW future staple choose ε(p,S)=pₓSᵧ−pᵧSₓ, q=(pₓ+i pᵧ)/M and P±=Sₓ±iSᵧ. The source projectors yield Fodd=Im(P₋q) f₁T⊥ and Hₓₓ+iHₓᵧ=+i h₁qP₊/2 for restricted linearity. The opposite staple changes the sign of both terms. Reversing transverse Lorentz dot products to Euclidean components gives p_T²=−t and p_T·S_T=−p·S. The source convention Γ=xΦ accounts for the extra x on Fig. 3. The BCR overlap orders parton helicity first and target helicity second, with A* at the row index. Its STF spin response contains h₁P₊ + h₁T⊥ q²P₋/2, where h₁=h₁T+t h₁T⊥/(2M²). Direct Gram matrices include off-diagonal imaginary coherences. [BCR quark model](https://arxiv.org/abs/0807.0323)

In the canonical p shell, the rank-three spin response is proportional to Rᵢⱼₖ p̂ⱼp̂ₖ. Its orbital azimuthal order is at most two. In qP₊ the conjugate target component with m=2 or 3 would require orbital order 1+m. This excludes the upper h₃₂[4] and h₃₃[5] terms. A q³P₋ input could supply the upper branch, but the restricted source has h₁T⊥=0 and h₁L⊥=0. The lower h₃₃[1] remains allowed. The even-rank helicity responses vanish because the canonical spin vector has only odd target ranks. Independent term ablation and arbitrary-azimuth reconstruction test these assignments. Angular integration of the normalized canonical Clebsch–Gordan density gives unit trace for any unit-trace target state.

Prior nuclear moments, the motion decomposition, radius sensitivity and the exploratory rotation are recorded in `results/phase2/{canonical_moments.json,mechanisms.csv,sensitivity.npz,radial.json,rotated_moments.json}` at the base commit. The spin-one deuteron calculation by Xie et al. uses different target projectors and an effective vertex. A matched numerical deuteron comparison is outside this focused release. [Deuteron calculation](https://doi.org/10.1103/h3ym-dkr1)
