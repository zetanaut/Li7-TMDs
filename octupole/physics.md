# Lithium-7 octupole coefficients at native model scales

In the specified one-body recoil model, the valence-quark and same-direction WW gluon calculations supply a value or a model selection rule for each of the fourteen octupole structures. At seven anchor cells, fourteen up-valence and fourteen gluon entries resolve at each nonzero benchmark sign. Thirteen down-valence entries resolve. The axial-spectator choice gives an exact zero for the remaining entry. The tree and single-exchange sectors have different spectral properties.

## Two upper gluon branches

At $\bar x=0.30,\ k_T=0.45$ GeV, the future-staple results below use $Q=1.64$ GeV, HO width 0.11 GeV, and $c_P=+0.414$ GeV². Here $w=c_n(k_T/M_A)^n C_\nu$. The figures multiply $w$ by $x_A=\bar x/7$.

| Gluon branch | $w$ (GeV⁻²) | $x_A w$ (GeV⁻²) | $w/f_{00}^{\rm tree}$ |
|---|---:|---:|---:|
| $h_{32}^{[4]}$ | −4.38229 × 10⁻⁴ | −1.87813 × 10⁻⁵ | −1.79406 × 10⁻⁵ |
| $h_{33}^{[5]}$ | −1.17003 × 10⁻⁴ | −5.01442 × 10⁻⁶ | −4.78998 × 10⁻⁶ |

Both entries vanish for a Dirac-only rescattering vertex. The upper-branch projections reverse with either $c_P$ or the staple and halve at $c_P=+0.207$. Other odd coefficients can have a Dirac offset. The common denominator at this point is 24.42668 GeV⁻². Ratios characterize the model response. Interpretation as a measured asymmetry would require a process and the appropriate convolutions.

## Cut and normalization

The eikonal and intermediate-spectator poles put $\ell^+=0$ and $R_2^2=X^2$. The central insertion uses $\ell=R-R_2$. The $i\sigma^{+\nu}\ell_\nu/(2M)$ term becomes $-[\gamma^+,\slashed\ell]/(4M)$. Its commutator eliminates the $\ell^-\gamma^+$ part of the numerator. With a real coefficient and the **prescribed common transverse dipole kernel**, multiplying the central vertex by this polynomial neither moves a cut pole nor adds one. Reversing the eikonal prescription reverses the absorptive term. These facts support reusing the cut in this effective model. The source allows independent central form factors before specializing them. [Bacchetta, Celiberto and Radici, Eqs. 15, 20 and 29–33](https://arxiv.org/html/2402.17556v1)

The transverse kernel is an explicit modeling assumption. In particular, $\ell^+=0$ gives $\ell^2=-\ell_T^2$. A literal covariant dipole depending on $\ell^2$ alone would give a central denominator involving $\ell_T^2+\Lambda^2$. The adopted source reduction instead supplies $\ell_T^2+L(x,X)$. The two central insertions use this same reduced radial weight throughout. A derivation for a different off-shell form factor or a fit of $c_P$ would require additional input.

For the Dirac term $\langle\ell_x\rangle=-pD/2$, $D=-2P^+D_2$ and $F_y=4\langle\ell_x\rangle d(x-1)/x$ before the common factor. Using $f_S=-MF_y/p$ fixes $N=-12xg_s(1-x)^4/[(2\pi)^3(t+L)^2]$. Together these give the restricted Sivers numerator $-48g_s\kappa_1^3 M(1-x)^5d P^+D_2$. The control fixes the sign and normalization before inserting $c_P$. After stripping $N\kappa_1^2 c_P$, the identity $H_x+H_y=-4p(1-x)^2tQ/(Mx^2)$ supplies orbital rank three. Coupling this term to the degree-two p-shell density allows the two upper gluon branches. The symbolic trace, 45 direct polar comparisons and independent helicity map test the spin phases as well as the magnitudes. The largest scaled polar discrepancy was $4.11\times10^{-14}$.

The restricted replica uses $\kappa_1=1.28$ GeV², $\kappa_2=0$ and $\Lambda=0.384$ GeV. The chosen rescattering couplings span $0,\pm0.207,\pm0.414$ GeV² with a common emission vertex. The unit-Pauli block is the coefficient of the numerical coupling expressed in GeV². It gives the interference contribution at $c_P=1$ GeV². Multiply this block by $c_P/(1\,\mathrm{GeV}^2)$ and add the restricted signed block. The 30 archived restricted Fig. 3 ordinates pass their graphical tolerance. For nucleon $h_1$, journal Table 7 gives $C_{111}^{[h_1],2}=-96 M_N[X-M_N(1-x_N)]$ in the $\kappa_1^3D_2$ contribution. Here $X$ is the spectator mass and $D_2$ is the source master integral. Printed Eq. (42) instead uses the bracket $M_N-X(1-x_N)$. The fixed-mass cut trace and published restricted-emission curves support the Table 7 choice. [Source comparison](../recovery/SOURCE_ISSUE.md) The earlier full two-vertex tables passed 2 of 40 source checks and contribute no production coefficients. The full-vertex replica-11 emission fit supplies the reference magnitude 0.414 GeV². The 0.207 GeV² scenarios use half this magnitude. The independent rescattering coefficient is varied without a fit. [Journal article](https://doi.org/10.1140/epjc/s10052-024-12927-y)

The quark input keeps the native BCR08 transverse axial-spectator option, $Q^2=0.30$ GeV² and the figure-calibrated $\alpha_s=0.30$. All 22 archived figure ordinates reproduce within their tolerances. All three signed octupole TMDs for unpolarized quarks resolve at the anchors for each valence flavor. Of the eight BCR inputs isolated in the ablation, only rank-two pretzelosity contributes to up-valence $h_{33}^{[4]}$. It vanishes at the axial down-valence vertex. The nuclear spin density supplies at most two further units of orbital rank, so the other inputs cannot replace it. [Bacchetta, Conti and Radici](https://doi.org/10.1103/PhysRevD.78.074010)

The native BCR proton valence integrals are 1.84313 for up and 0.77440 for down. With three protons, four neutrons and isospin interchange, the lithium integrals are 8.62699 for up and 9.69572 for down. Absolute densities retain these input normalizations. Each ratio uses the matching flavor’s tree density, including proton and neutron contributions with those same weights. Run `PYTHONPATH=src:. python octupole/source_comparison.py` to reproduce the proton integrals in `octupole/source_comparison/native_integrals.json`.

## Interference strength and spectral acceptance

The table counts constituent cells with a negative eigenvalue below $ -10^{-12}\|J_0\|_2$, on the 25-point positive-staple scan. Fractions in the nuclear source-density screen use the local signed-matrix norm. The spectra include all eigenvalues so the tolerances can be changed.

| $\lambda_{\rm odd}$ | 0 | .001 | .01 | .1 | .25 | .5 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| WW gluon, $c_P=+.414$ | 0 | 0 | 0 | 0 | 3 | 11 | 20 |
| WW gluon, $c_P=-.414$ | 0 | 0 | 0 | 0 | 9 | 18 | 22 |
| Up valence | 0 | 25 | 25 | 25 | 25 | 25 | 25 |
| Down valence | 0 | 25 | 25 | 25 | 25 | 25 | 25 |

The largest constituent ratios $\|J_{\rm odd}\|_2/\|J_0\|_2$ are 0.167 and 0.393 for the positive and negative gluon benchmarks. Their most negative eigenvalues at full strength are −0.00220 and −0.0135 in units of the tree trace. At $x_N=.60,\ k_T=.10$ GeV both signed matrices pass, with norm ratios 0.0149 and 0.0202. This identifies a sampled region with a small correction. It provides no uniform expansion bound.

The mass-integrated gluon trees have a finite gap on this scan. The BCR trees have one null direction for up and two for down. Projecting the odd operator entirely into the null subspace gives a norm below $1.2\times10^{-16}\|J_0\|_2$. Its matrix elements between the null subspace and the positive eigenspace reach 0.146 and 0.418 in the same units. Second-order mixing in the eigenvalue problem gives a negative shift proportional to $\lambda_{\rm odd}^2$, visible already between .001 and .01. This diagonalization concerns the truncated operator. An order-squared interaction amplitude would require reconstructing the indexed cut amplitude at fixed spectator mass.

The nuclear matrices at all seven anchors have positive tree gaps and pass at full strength for both benchmark signs and both valence flavors. At the central gluon benchmark the positive-coupling nuclear norm ratio is 0.0166, yet the density fraction sampling negative constituent matrices is 0.99999999. Nuclear smearing can give a positive joint matrix even where the underlying signed constituent calculation fails positivity. The tables retain the interference estimates without eigenvalue modification.

## Transverse integral and coverage

Shifting $k_T$ to the intrinsic momentum at fixed nuclear momentum has unit Jacobian. Each complex odd gluon tensor component has angular harmonics of nonzero rank. Their intrinsic angular integrals vanish before multiplication by the nuclear spin density, so the rank-zero nuclear $h_{32}^{[0]}$ supplies no straight-link collinear PDF in this convolution. An independent lab-frame integral at $\bar x=.30$ and $c_P=+.414$ gives positive and negative areas of approximately $+0.00108758$ and $-0.00108758$. Their relative residual is $7.7\times10^{-14}$ at order 40. The canonical quark local-moment replay agrees with the archived results.

| Entry or input | Interpretation |
|---|---|
| Equal-direction WW and single-staple quarks | Both directions included. The reversal sign is a physical link-symmetry constraint. Odd contributions cancel in the staple average. |
| Link-even native tree coefficients | Tree-model values, with source and nuclear spectral evidence. |
| Link-odd coefficients at nonzero interaction | Signed single-exchange estimates. Numerical and domain acceptance are independent of positivity. |
| Dirac upper gluon branches and axial down-valence upper branch | Model selection zeros under the specified vertex and orbital assumptions. |
| Small or rejected cells | Raw projection, error, denominator and masks retained. A plot gap records the failed display criterion. |
| Sea and mixed-link gluons | Constituent inputs absent. No coefficient value assigned. |

Across the 486 distinct dense cells at the central HO width, each gluon benchmark sign resolves 6,797 of 6,804 octupole entries. Up valence resolves 6,800 of 6,804. Down valence resolves 6,318, with 486 axial-spectator zeros. The seven unresolved entries per gluon sign and four for up valence remain gaps in the figures. The direct tables cover all 32 coefficients of each flavor. The separate width and coupling variations carry no statistical coverage. The calculations use the native scale for each sector, with no quark–gluon evolution or common-scale fit.
