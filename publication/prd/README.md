# Lithium-7 model and reproduction

The canonical model is frozen at reviewed revision `83105b0fd22c6869b454210ebb35349f4d56b166`, with restricted-source recovery at `6b1882fa8679aa07fa7761ac996b4d481fc89e01`. The original submission reference is `19fa1a9719ca71fe5325243cf695d2ded2d890b4`. The public integration preserves the intervening upstream work at `024d3f9faf70681486cff4f5207435e43ab8d68c`.

## Native model and coarse data

| Use | Model | Scale and staple |
|---|---|---|
| Primary valence u, d | A-BCR08_tree-v1 | Q=√0.30 GeV, future/past quark |
| Primary gluon | R1-tree-v1 | Q=1.64 GeV, WW [+,+]/[−,−], restricted replica 11 |
| Helicity comparison | A-minimal_JAM22-v1 and BDSSV24/NNPDF4.0 | Q=2.49622 GeV, β=0.25 GeV²; valence differences in numerator and denominator |
| Main signed diagnostic | R1-Sivers-v1 | WW, matching restricted tree denominator |
| Secondary | A-PVGlue20-v1 (even), A-BCR08-v1, R1-Table7-v1, R1-Eq42-v1 | Native scales; the two linearity expressions are a source sensitivity |

The native quark and gluon models are calculated at different scales. The source and normalization registry is in [phase2/INPUTS.md](../../phase2/INPUTS.md). The [32-slot table](../../results/phase2_recovery/coefficients.csv) contains the raw coefficient, physical weighted harmonic, f00, resolved ratio, absolute integration error, resolution status and spectral/coverage flags. Use `export_coefficients` below for both staples. Its `audit_link` identifies the orientation on which the archived matrix audit was performed. New signed ratios and exact zero labels are in the [derived 14-slot table](../../results/final_model/octupoles.csv). See the [benchmark interpretation](../../final_model/SCIENTIFIC_SUMMARY.md) and [spin-one comparison](deuteron.md).

## Reproduction from the repository root

Install Python 3.11 and the pinned CPU dependencies. The native smoke check needs no fitted PDF grid. It directly convolves 32 coefficients per parton, compares with the archived rows using their reported errors, and prints the lower-rank and octupole benchmark.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r publication/prd/requirements.txt
export PYTHONPATH=src:.
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m publication.prd.check_native
python -m publication.prd.export_coefficients all_links.csv
```

For the earlier production chain use a separate checkout. The stages below write into the conventional results directories. Spectator calculations implement the published radial functions in phase2/native.py and recovery/model.py. Building the original phase2 tables from zero also needs the JAM inputs. The acquisition instructions, exact revisions, LHAPDF stage and generation commands are in [phase2/REPRODUCE.md](../../phase2/REPRODUCE.md). Pinned external-grid input checksums are in [the nuclear manifest](../../results/nuclear_model/review/manifest.json) and [the independent-fit hash list](../../results/phase2/independent_input_sha256.json). Commercial or other downstream reuse of third-party data is governed by its source terms. Repository code is covered by the [repository license](../../LICENSE).

After phase2.report, run the restricted, final-model and validation stages in order. The first two production commands can also start directly from the committed phase2/coefficients.csv.gz and the included native sources. The plotting functions for earlier stages are separate from the publication figures.

```sh
mkdir -p results/phase2_recovery results/final_model
python -m recovery.checks
python -m recovery.trace
python -m recovery.produce --smoke
python -m recovery.produce
python -m recovery.validate
python -m recovery.tables
python -m final_model.tables
python -m final_model.comparison
python -m final_model.positivity
python -m final_model.moments
python -m final_model.check_handoff publication/prd/reference_data
python -m final_model.validate
python -m phase2.validate
python -c 'from nuclear_model.checks import checks; print(checks())'
python scripts/run_validation.py --profile full --output-root ../formal-evidence
```

The full-support native valence moments reach an absolute residual of about 7×10⁻⁹, including the region x̄>1. At x̄=0.30 and k=0.45 GeV the signed gluon Sivers source fails the constituent positivity screen. Its ratio measures a signed finite-order response relative to its own positive tree f00. The restricted fit supplies only one fitted replica. Nuclear width sensitivity and numerical convergence are separate quantities.
