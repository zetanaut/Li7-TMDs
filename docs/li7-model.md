# Numerical model of polarized lithium-7

The spin-3/2 quark and gluon classifications each contain 32 independent coefficients, including 14 octupoles, for a specified flavor and gauge-link/color structure. The canonical one-body calculation assigns the target spin to a proton in a p-shell orbit. The other six nucleons contribute to the scalar density. The oscillator widths are 0.11 GeV and the residual-system separation energy is 0.010 GeV.

At nuclear fraction $x_A=0.30/7$ and $k_T=0.45$ GeV, the tree models give these ratios per unit target multipole.

| Parton | Native input | Q (GeV) | Helicity octupole g30/f00 | Number quadrupole f20/f00 |
|---|---|---:|---:|---:|
| u valence | BCR tree | 0.5477 | −0.0001845 | +0.0013841 |
| d valence | BCR tree | 0.5477 | −0.0006083 | +0.0010155 |
| g | Restricted WW tree, replica 11 | 1.64 | +0.0007255 | −0.0006007 |

The per-nucleon plotting variable is $\bar x=7x_A$. A nucleon with nuclear plus fraction $y$ is sampled at $x_N=x_A/y$. The physical weighted coefficient is $w=c_n(k_T/M_A)^n C$. Tables give $w$ in GeV⁻² per unit nuclear fraction and the article plots use $x_Aw$. Reversing both legs of the WW staple changes the sign of the Sivers-driven odd response. The tree coefficients have the same value on both staples.

The native spectator sector has no fitted sea. A separate helicity comparison uses collinear JAM and BDSSV24/NNPDF inputs at 2.49622 GeV with a Gaussian transverse width of 0.25 GeV². Its valence result subtracts the antiquark in both numerator and denominator. Model dependence includes a change of sign in u-valence helicity relative to BCR. The retained Woods–Saxon and oscillator calculations quantify sensitivity to the nuclear radial input. The JAM partonic momentum sum is 0.992245 in the nuclear model.

The restricted Sivers source supplies signed, finite-order responses normalized to its matching positive tree number density. Constituent positivity fails at the benchmark even though the integrated nuclear matrix has a positive minimum eigenvalue. The disputed linearity expressions enter separate sensitivity scenarios. Full two-vertex odd inputs remain unavailable. A selection rule, an input omitted by a model, an unresolved amplitude, and an unavailable source have separate table statuses.

The model and reproduction files are in the [PRD software directory](https://github.com/zetanaut/Li7-TMDs/tree/prd-publication/publication/prd). The original coarse [32-slot coefficients](https://github.com/zetanaut/Li7-TMDs/blob/prd-publication/results/phase2_recovery/coefficients.csv) retain their numerical errors, masks, links, native scales and units.

## Publication figures

The tree panels show $x_A w$ with a three-width oscillator envelope at $\bar x=0.30$. All three widths must meet the numerical criteria. The signed gluon panels use $10^3 w/f_{00}^{\rm tree}$ on the future WW staple. Their source fails the positive-density interpretation at the benchmark. Each plot uses directly calculated samples and displays gaps at rejected points.

- [Gluon helicity](https://github.com/zetanaut/Li7-TMDs/blob/prd-publication/publication/prd/figures/li7_gluon_helicity.png)
- [Quark helicity](https://github.com/zetanaut/Li7-TMDs/blob/prd-publication/publication/prd/figures/li7_quark_helicity.png)
- [Quark helicity flip](https://github.com/zetanaut/Li7-TMDs/blob/prd-publication/publication/prd/figures/li7_quark_octupoles.png)
- [Signed gluon Sivers](https://github.com/zetanaut/Li7-TMDs/blob/prd-publication/publication/prd/figures/li7_gluon_sivers_signed.png)

The [reproduction guide](https://github.com/zetanaut/Li7-TMDs/tree/prd-publication/publication/prd) includes the vector files, the raw and screened 23,400-row tables, the full production command and convergence evidence.
