# Quark and gluon TMDs of polarized lithium-7

A polarized lithium-7 nucleus has spin 3/2. Its rank-three polarization gives access to octupole distributions in addition to the unpolarized, vector, and quadrupole terms. This repository contains the quark and gluon transverse-momentum-dependent (TMD) calculations, their numerical tables, and the checks of the underlying spin algebra.

**[Lithium-7 TMD results](docs/li7-model.md)** · [Data and reproduction commands](models/lithium7/README.md) · [Technical companion (PDF)](technical-companion/technical_companion.pdf)

The shell-model impulse calculation gives opposite signs for the valence-quark and gluon longitudinal helicity octupoles at x̄ = 0.30 and kₜ = 0.45 GeV. The ratio g₃₀/f₀₀ is −0.0001845 for valence u, −0.0006083 for valence d, and +0.0007255 for gluons at their respective model scales.

[![Calculated valence-quark helicity octupoles in lithium-7 as functions of transverse momentum squared](models/lithium7/figures/li7_quark_helicity.png)](docs/li7-model.md)

The six publication figures show gluon and quark helicity, quark helicity flip, the up-valence response at x̄ = 0.30 and 0.60, gluon linear polarization, and octupole TMDs for unpolarized partons. [Figures and reproduction scripts](models/lithium7/figure_reproduction/README.md) The shaded areas show sensitivity to the nuclear oscillator width.

## Single-exchange octupole model

The independent Pauli coupling generates the two upper gluon linear-polarization branches. Single-gluon exchange in the Bacchetta–Conti–Radici (BCR) valence model supplies the signed octupoles for unpolarized quarks. The tables cover all 32 coefficients per flavor at 486 kinematic cells, with separate flags for numerical resolution and positivity. [Model, tables and figures](octupole/README.md) · [Versioned data release](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

## Spin algebra and response functions

For each specified flavor and gauge-link/color structure there are 32 leading-twist quark coefficients and 32 gluon coefficients. In each sector, polarization ranks 0, 1, 2, and 3 contribute 2, 6, 10, and 14 coefficients. The technical companion by Brandon B. Le and Dustin Keller gives the conventions, response catalogs, and derivations. [Report and source](technical-companion/README.md) · [Quark basis](docs/quark-basis.md) · [Gluon basis](docs/gluon-basis.md)

## Reproduce the calculations

Install Python 3.11 and run the following from the repository root to evaluate 32 native tree coefficients for each of valence u, valence d, and gluons.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r models/lithium7/requirements.txt
PYTHONPATH=src:. python -m models.lithium7.check_native
```

[Generate all 780 numerical evaluations and plots](models/lithium7/README.md) · [Run the symbolic and Born checks](docs/reproducing-results.md) · [Validation workflow](https://github.com/zetanaut/Li7-TMDs/actions/workflows/validation.yml)

[Scientific documentation](https://zetanaut.github.io/Li7-TMDs/) · [MIT license](LICENSE)
