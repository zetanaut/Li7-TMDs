# Quark and gluon TMDs of polarized lithium-7

A polarized lithium-7 nucleus has spin 3/2. Its rank-three polarization gives access to octupole distributions in addition to the unpolarized, vector, and quadrupole terms. This repository contains the quark and gluon transverse-momentum-dependent (TMD) calculations, their numerical tables, and the checks of the underlying spin algebra.

**[Lithium-7 TMD results](li7-model.md)** · [Data and reproduction commands](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7) · [Technical companion (PDF)](https://github.com/zetanaut/Li7-TMDs/blob/main/technical-companion/technical_companion.pdf)

The shell-model impulse calculation gives opposite signs for the valence-quark and gluon longitudinal helicity octupoles at x̄ = 0.30 and kₜ = 0.45 GeV. The ratio g₃₀/f₀₀ is −0.0001845 for valence u, −0.0006083 for valence d, and +0.0007255 for gluons at their respective model scales.

The independent coefficient count is **32 quark and 32 gluon coefficients** per specified flavor and gauge-link/color class. In either sector the ranks K = 0, 1, 2, 3 contribute 2, 6, 10, and 14 coefficients. The new spin-3/2 sector is the rank-3 octupole.

The [six publication figures](li7-model.md#publication-figures) cover gluon and quark helicity, quark helicity flip, a focused up-valence comparison at x̄ = 0.30 and 0.60, gluon linear polarization, and TMDs for unpolarized partons. [Reproduce the figures and nuclear-motion comparison](reproducing-results.md#nuclear-model-results)

## Single-exchange octupole model

The independent Pauli coupling generates the two upper gluon linear-polarization branches. Single-gluon exchange in the Bacchetta–Conti–Radici (BCR) valence model supplies the signed octupoles for unpolarized quarks. The tables cover all 32 coefficients per flavor at 486 kinematic cells, with separate flags for numerical resolution and positivity. [Model, tables and figures](https://github.com/zetanaut/Li7-TMDs/tree/main/octupole) · [Versioned data release](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

## Recommended reading/running order

1. [Physics overview](physics-overview.md)
2. [Spin-3/2 polarization](spin32-polarization.md)
3. [Two-dimensional transverse STF tensors](transverse-stf.md)
4. Run `python src/validate_spin32_tmd.py`
5. [Quark basis](quark-basis.md)
6. [Gluon basis](gluon-basis.md)
7. [SIDIS trace validation](sidis-validation.md)
8. Run `python src/gluon_born_response.py`
9. [Gluon Born response](gluon-hard-response.md)
10. Inspect the [plots and JSON reports](reproducing-results.md)

A **spin-density multipole** is a part of the target's 4 × 4 spin-density matrix that transforms with a definite rotational rank. An **STF tensor** is symmetric under exchange of its indices and has zero contraction (trace) over any index pair. A **TMD** is a scalar coefficient in a correlator that retains partonic transverse momentum.
