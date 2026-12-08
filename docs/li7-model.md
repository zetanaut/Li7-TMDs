# Lithium-7 TMD results

The spin-3/2 quark and gluon classifications each contain 32 independent coefficients, including 14 octupoles, for a specified flavor and gauge-link/color structure. The one-body shell-model calculation assigns the target spin to a proton in a p-shell orbit. The other six nucleons contribute to the scalar density. The oscillator widths are 0.11 GeV and the residual-system separation energy is 0.010 GeV.

## Benchmark

At nuclear fraction $x_A=0.30/7$ and $k_T=0.45$ GeV, the tree models give these ratios per unit target multipole.

| Parton | Native input | Q (GeV) | Helicity octupole g30/f00 | Number quadrupole f20/f00 |
|---|---|---:|---:|---:|
| u valence | BCR tree | 0.5477 | −0.0001845 | +0.0013841 |
| d valence | BCR tree | 0.5477 | −0.0006083 | +0.0010155 |
| g | Restricted WW tree, replica 11 | 1.64 | +0.0007255 | −0.0006007 |

## Central Pauli rescattering

The gluon extension uses restricted replica-11 emission at $Q=1.64$ GeV, with κ₁ = 1.28 GeV² and Λ = 0.384 GeV. The independent rescattering coupling takes the values $c_P=0$, ±0.207 and ±0.414 GeV². The direct cut trace reproduces the restricted Table VII linearity convention when $c_P=0$. For the future WW staple at the benchmark above and $c_P=+0.414$ GeV², the weighted branches $h_{32}^{[4]}$ and $h_{33}^{[5]}$ are −4.38229 × 10⁻⁴ and −1.17003 × 10⁻⁴ GeV⁻². Both vanish at $c_P=0$ and reverse sign with the coupling. The plot ordinate includes the additional factor $x_A$.

The unit-Pauli interference is evaluated at 1 GeV² and scales linearly with the numerical coupling expressed in GeV².

The BCR08 quark calculation keeps its native $Q^2=0.30$ GeV² and figure-calibrated coupling. All three octupole TMDs for unpolarized valence quarks resolve at the seven anchors. Term ablation identifies the down-valence fourth-order helicity-flip branch as an axial-spectator selection zero. At full positive benchmark coupling, 20 of 25 constituent gluon matrices have a negative eigenvalue. The single-exchange results carry that spectral limitation. [Derivation and spectral scan](https://github.com/zetanaut/Li7-TMDs/blob/main/octupole/physics.md) · [Numerical tables and figure atlas](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.2)

## Publication figures

The five density figures show x_A w in GeV⁻². [Vector figures and reproduction archive](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.2) Shading spans the three oscillator widths 0.09, 0.11, and 0.13 GeV where all three calculations pass at x̄ = 0.30. Lines join adjacent accepted samples.

### Gluon helicity

![Gluon helicity in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_gluon_helicity.png)

The transverse-momentum and momentum-fraction slices show the four helicity responses of the restricted gluon tree model. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/figures/li7_gluon_helicity.pdf)

### Valence-quark helicity

![Valence-quark helicity in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_quark_helicity.png)

The valence-u and valence-d panels show the four helicity responses at x̄ = 0.30. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/figures/li7_quark_helicity.pdf)

### Valence-quark helicity flip

![Valence-quark helicity flip in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_quark_octupoles.png)

Seven helicity-flip structures are shown for each flavor. The down-valence upper branch is an axial-spectator selection zero. Gaps mark samples that fail the numerical criteria. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/figures/li7_quark_octupoles.pdf)

### Gluon linear polarization

![Gluon linear polarization in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_gluon_linear_octupoles_prd.png)

Seven linear-polarization octupoles at five rescattering couplings. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1.0.2/li7_gluon_linear_octupoles_prd.pdf)

### Unpolarized gluons and valence quarks

![Unpolarized gluons and valence quarks in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_number_octupoles.png)

The f31, f32 and f33 responses for gluons, up valence and down valence. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/releases/download/octupole-v1.0.2/li7_number_octupoles.pdf)

## Restricted-model control: signed gluon Sivers response

![Signed gluon Sivers response in polarized lithium-7](https://raw.githubusercontent.com/zetanaut/Li7-TMDs/main/models/lithium7/figures/li7_gluon_sivers_signed.png)

The ordinate is 1,000 times the weighted response divided by the matching tree density. The sign shown uses the future-pointing WW staple. [Vector PDF](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/figures/li7_gluon_sivers_signed.pdf)

## Native nuclear motion

At x̄ = 0.30, k_T = 0.45 GeV and width 0.11 GeV, longitudinal recoil alone gives gluon w(g31) = 0.0120858117913 GeV⁻². Shifting the transverse argument alone gives 0.000832294057124 GeV⁻². Applying both gives 0.000983386085900 GeV⁻². Freezing both leaves a residual of −9.94 × 10⁻¹⁶ GeV⁻². All four calculations use the same nuclear spin-orbital density. Recoil changes the sampled longitudinal fraction, while transverse motion shifts the parton momentum by −x_N p_T. The responses are per unit target component and do not add linearly. Their tree denominators also vary. The separate peak check gives an up-valence g31/f00 of −0.03392514 at the original sampled point (0.60, 0.25 GeV). The newer dense fraction slices extend to 0.45. [Switch definitions and comparison tolerances](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7/physical_checks) · [384 native-motion coefficients](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/physical_checks/expected/native_motion_ablation.csv)

## Data and reproduction

[Figure and nuclear-motion commands](reproducing-results.md#nuclear-model-results) · [Raw dense table](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/plot_data/dense_curves.csv) · [Screened table](https://github.com/zetanaut/Li7-TMDs/blob/main/models/lithium7/plot_data/dense_curves_screened.csv) · [32-coefficient tables](https://github.com/zetanaut/Li7-TMDs/blob/main/results/phase2_recovery/coefficients.csv) · [Run the model](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7)

## Conventions and model limits

The per-nucleon plotting variable is $\bar x=7x_A$. A nucleon with nuclear plus fraction $y$ is sampled at $x_N=x_A/y$. The physical weighted coefficient is $w=c_n(k_T/M_A)^n C$. Tables give $w$ in GeV⁻² per unit nuclear fraction and the density plots use $x_Aw$. Reversing both legs of the WW staple changes the sign of the Sivers-driven odd response. The tree coefficients have the same value on both staples.

The native BCR proton up- and down-valence integrals are 1.84313 and 0.77440. Three protons and four neutrons give corresponding lithium counts of 8.62699 and 9.69572. Absolute densities retain those normalizations, and ratios use the matching flavor density with the same nuclear weights. The native quark and gluon inputs have separate scales and no common evolution. The independently chosen Pauli couplings and oscillator widths describe model sensitivity. [Normalization and source comparison](https://github.com/zetanaut/Li7-TMDs/blob/main/octupole/physics.md)

The native spectator sector has no fitted sea. A separate helicity comparison uses collinear JAM and BDSSV24/NNPDF inputs at 2.49622 GeV with a Gaussian transverse width of 0.25 GeV². Its valence result subtracts the antiquark in both numerator and denominator. Model dependence includes a change of sign in u-valence helicity relative to BCR. The retained Woods–Saxon and oscillator calculations quantify sensitivity to the nuclear radial input. The JAM partonic momentum sum is 0.992245 in the nuclear model.

The restricted Sivers source supplies signed, finite-order responses normalized to its matching positive tree number density. Constituent positivity fails at the benchmark even though the integrated nuclear matrix has a positive minimum eigenvalue. The disputed linearity expressions enter separate sensitivity scenarios. Full two-vertex odd inputs remain unavailable. A selection rule, an input omitted by a model, an unresolved amplitude, and an unavailable source have separate table statuses.

[Technical companion by Brandon B. Le and Dustin Keller (PDF)](https://github.com/zetanaut/Li7-TMDs/blob/main/technical-companion/technical_companion.pdf)
