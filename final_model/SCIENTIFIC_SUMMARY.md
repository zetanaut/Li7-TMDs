# Lithium-7 octupoles with tree and restricted Dirac inputs

These benchmarks describe the tree inputs and the Dirac-only gluon rescattering control. The [current calculation](../octupole/physics.md) includes the independent Pauli interaction, which generates the two upper gluon branches. The valence-quark inputs retain the BCR single-exchange prescription.

## 1. Native tree estimates

At x̄ = 7x_A = 0.30 and k = 0.45 GeV, the helicity octupole g₃₀/f₀₀ is **−0.0001845 for u valence, −0.0006083 for d valence and +0.0007255 for gluons**. The first two results use the BCR tree at Q = √0.3 GeV. The third uses the restricted replica-11 gluon tree at Q = 1.64 GeV. These inputs have independently audited positive spectral densities. Their different scales preclude a combined partonic momentum budget.

The table gives **1,000 × weighted harmonic / f₀₀** per unit target octupole on the future staple, [+] for quarks and [+,+] for gluons. The respective f₀₀ values are 34.75164, 39.02481 and 24.42668 GeV⁻². The bracketed index is the transverse harmonic order. The benchmark CSV gives absolute amplitudes and errors for all 42 entries.

| Quark slot | BCR uᵥ | BCR dᵥ | Gluon slot | Restricted g |
|---|---:|---:|---|---:|
| g.30[0] | −0.1845 | −0.6083 | g.30[0] | +0.7255 |
| h.30[1] | −2.6577 | +2.1037 | h.30[2] | input zero |
| f.31[1] | input zero | input zero | f.31[1] | input zero |
| g.31[1] | +4.5588 | +0.3749 | g.31[1] | +0.0403 |
| h.31[0] | +0.3365 | −0.3751 | h.31[1] | input zero |
| h.31[2] | −1.6239 | +0.1519 | h.31[3] | input zero |
| f.32[2] | input zero | input zero | f.32[2] | input zero |
| g.32[2] | +0.3766 | +0.4439 | g.32[2] | −0.2259 |
| h.32[1] | +0.8419 | −0.2176 | h.32[0] | input zero |
| h.32[3] | +0.1949 | −0.4457 | h.32[4] | selection zero |
| f.33[3] | input zero | input zero | f.33[3] | input zero |
| g.33[3] | −0.8647 | −0.2737 | g.33[3] | −0.2271 |
| h.33[2] | −0.5931 | +0.0865 | h.33[1] | input zero |
| h.33[4] | +0.3133 | axial-spectator zero | h.33[5] | selection zero |

BCR has eleven allowed even-link slots and three absent odd inputs. For dᵥ, the original projection of h.33[4] lay below its absolute error of 8.32 × 10⁻¹³ GeV⁻². Isolating the BCR terms establishes a selection zero because the chosen axial spectator has zero pretzelosity. The restricted gluon tree has four even-link helicity slots and ten odd slots with zero tree response. Two of the latter also vanish with the restricted one-loop inputs. Its linearity couples as qP₊. The conjugate m=2,3 upper branches need orbital order 1+m, while the canonical p-shell spin density is quadratic in momentum. The restricted vertex omits q³P₋ and the longitudinal odd linearity. Term ablation and angular reconstruction support the zeros in h.32[4] and h.33[5]. An odd-staple rank-zero harmonic h.32[0] remains possible. Its unregulated transverse integral cannot establish a straight-link collinear gluon transversity PDF.

## 2. Helicity inputs and nuclear origin

The central oscillator has aₚ=aₛ=0.11 GeV, separation energy 0.010 GeV and transverse recoil. An active p-shell proton carries the target polarization. Scalar spectators give the integrated counts of three protons and four neutrons. For the minimal PDF models the intrinsic profile is Gaussian with β=0.25 GeV² and the transverse-spin helicity worm gear is omitted. At Q=2.49622 GeV the following matched central ratios are obtained with this same nuclear model.

| Parton | JAM g₃₀/f₀₀ | BDSSV24/NNPDF g₃₀/f₀₀ |
|---|---:|---:|
| u | +0.001332 | +0.001485 |
| d | −0.000433 | −0.000415 |
| u−ū | +0.001401 | +0.001563 |
| d−d̄ | −0.000419 | −0.000463 |
| g | +0.000284 | +0.000738 |

The u-valence sign changes between the native tree and Gaussian PDF models. The full PVGlue20 T-even tree gives +0.000435 for gluons at 1.64 GeV. Collinear input evolution fixes the PDF scale only. In the minimal model the helicity response is proportional to P_z. Its octupole term contracts R_zij with pᵢpⱼ, whose azimuthal order is at most two. A pure m=3 tensor has only transverse indices, so its coefficient vanishes before convolution. Native transverse-spin worm gears can populate g.33[3].

In the linear-fraction, small-width expansion the leading collinear result is −7aₚ²(2Δf + 4xΔf′ + x²Δf″)/(3M_N²), evaluated at x=x̄. Endpoints, finite width and transverse recoil limit this approximation. At the benchmark the JAM u amplitude is zero to roundoff with both motion mechanisms frozen, +0.052972 with longitudinal motion alone, −0.002649 with transverse motion alone and +0.050298 GeV⁻² with both. The JAM gluon ratio varies from +0.000199 to +0.000376 on changing both oscillator widths from 0.09 to 0.13 GeV. Radius-matched Woods–Saxon gives +0.000289. The JAM gluon PDF-replica 16th–84th percentiles are +0.000194 to +0.000845 under independent polarized and unpolarized ensemble pairing. These separate variations measure different sources of sensitivity.

The canonical plus-momentum sum is 0.992107 in the nucleon sector and 0.992245 for nuclear partons with JAM. JAM valence integrals are 9.99714 and 10.99605 against nominal 10 and 11. The native BCR fit itself integrates to 1.84313 uᵥ and 0.77440 dᵥ per proton. Each normalization is retained as calculated.

The Cartesian p-shell identities agree with the independent coupled-spin density within 7.2 × 10⁻¹⁵. Both projections in manuscript Eq. (171) agree to 10⁻¹⁶. Direct integration of the native BCR collinear g₃₀ and h₃₁[0] gives |moment| below 7 × 10⁻⁹ across both flavors, both Mellin indices and three integration settings. For uᵥ transversity, the region x̄>1 alone contributes +0.000630 to N=1. The full support is needed for the cancellation. For axial N=1,2 the respective flavor combinations are q+q̄ and q−q̄. For transversity the order reverses. BCR assumes zero sea within its valence model. The earlier direct finite-window JAM check gives −1.53 × 10⁻⁵ for u axial N=1 and −3.83 × 10⁻⁸ for u axial N=2. Its finite x window limits precision. No gluon first-moment axial condition is imposed.

## 3. Signed finite-order estimates

At the benchmark, the restricted future-staple Sivers term generates f.31[1], f.32[2] and f.33[3] of **−0.002781, −0.003563 and −0.001369 GeV⁻²**. Their signed responses relative to the matching tree f₀₀ are −1.1384 × 10⁻⁴, −1.4587 × 10⁻⁴ and −5.6029 × 10⁻⁵. All reverse sign on the opposite staple and are independent of the linearity expression. For h.33[1] the Table 7 and Eq. (42) amplitudes are −0.0004414 and −0.0001774 GeV⁻². The fixed-mass trace and 30/30 journal ordinate checks favor Table 7 for the restricted vertex. Author confirmation remains open. Only one fitted restricted replica is available.

The BCR one-loop source fails the constituent spectral test over essentially all benchmark weight. The restricted Table 7 negative-weight fraction is 0.99866, despite a nuclear minimum eigenvalue of +1.391. At x_N=0.1 and p_T=(0.2,0.3) GeV, the BCR tree null spaces have dimensions one (u) and two (d). Their odd operators projected onto these null spaces vanish within 10⁻¹⁶. The lowest eigenvalues scale as λ² over λ=0.001–0.01 on both links. At the gluon point x_N=0.1, |p_T|²=0.1 GeV², the tree has a positive gap and the minimum eigenvalue crosses zero at λ=0.64923. These pointwise results explain the need for separate signed diagnostics. They do not determine the higher-order amplitudes. The full two-vertex odd source remains unavailable. A matched spin-one deuteron comparison has not been established, so the proposed deuteron–lithium hierarchy remains untested.
