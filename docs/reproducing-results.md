# Reproducing results

## Nuclear model results

From the repository root, install `models/lithium7/figure_reproduction/requirements.txt` in a separate plotting environment, then run

```sh
python models/lithium7/figure_reproduction/reproduce_figures.py
```

In the Python 3.11 model environment, install `models/lithium7/requirements.txt` and run

```sh
python models/lithium7/physical_checks/reproduce_physical_checks.py . --output-dir li7-run/physical_checks --check all
```

The figure command reads the three general plotting tables and the 780-cell focused up-valence table. It redraws all six figures without running the convolution. The physical check evaluates the four nuclear-motion settings and repeats the sampled helicity peak at two quadrature orders. [Publication figures and reproduction archive](https://github.com/zetanaut/Li7-TMDs/releases/tag/octupole-v1.0.3)

To recalculate the focused table and plot it, install `models/lithium7/focused_g31/requirements.txt` in a separate calculation environment. The reference calculation used Python 3.12.16. Run from the repository root.

```sh
python models/lithium7/focused_g31/focused_g31.py --repo-root . --output-dir li7-run/focused_g31 --workers 4
```

[Focused grid, masks and calculation records](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7/focused_g31)

## Spin algebra and hard responses

The commands below reproduce the spin-algebra and hard-response checks. For the nuclear calculation, use the [lithium-7 model guide](https://github.com/zetanaut/Li7-TMDs/tree/main/models/lithium7). Install the dependencies in a dedicated Python environment.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python scripts/run_validation.py --profile baseline
```

`requirements-repro-py311.txt` records the exact package versions used for the Python 3.11 formal-validation environment. Install that file instead of `requirements.txt` when reproducing this environment; the recorded versions have been executed and passed `pip check` locally.

The runner prints a unique `Run directory: ...` path. Use that exact path for subsequent commands:

```bash
python scripts/update_report_summary.py --run-dir /path/printed/by/runner
python scripts/make_plots.py --run-dir /path/printed/by/runner
python -m unittest discover -s tests -v
mkdocs build --strict
python scripts/check_public_scope.py --site site
```

The baseline manifest records 49 legacy exact outcomes, five numerical diagnostics at the reference Born point, completeness of the 36-case grid, and three software tests that execute the calculations. The grid cases are parameter evaluations, not 36 new independent scientific identities. `validate_run` requires a complete run, the full required ID set, one run identity, matching source and input digests, computed ranks, and finite results. It rejects a failed or interrupted attempt even if an older passing run remains on disk.

```bash
python scripts/run_validation.py --profile full
```

The cumulative foundations profile and standalone exact certificates can be run with:

```sh
python scripts/run_validation.py --profile foundations --output-root validation_runs
python scripts/check_foundation_certificates.py
```

Pass the printed foundations run directory to `scripts/update_report_summary.py --run-dir RUN --output /tmp/li7-foundations-summary.md`. A passing foundations profile certifies only its listed finite checks.

The cumulative quark-process profile adds 32 SIDIS and 14 octupole DY exact response rows, an independent Gaussian integral for every row, massless QED current checks, and finite link-reversal algebra conditional on the field rule:

```sh
python scripts/run_validation.py --profile quark-processes --output-root /tmp/li7-runs
python scripts/update_report_summary.py --run-dir /tmp/li7-runs/PRINTED-RUN-DIRECTORY --output /tmp/li7-summary.md
```

The cumulative gluon profile adds the 32 gluon response rows, fourteen physical octupole modes, the angular certificate, independent direct Born amplitudes, high-precision cases, and the actual 483-case dense scan:

```sh
python scripts/run_validation.py --profile gluon-processes --output-root /tmp/li7-runs
python scripts/check_gluon_angular_certificate.py
```

The limit/moment/positivity profile contains all earlier required checks and the new finite calculations. The full profile additionally requires the physical-helicity and matrix-index convention-closure checks and must finish `COMPLETE/PASS` before a full-success summary is generated. Analytical assumptions remain listed separately.

```sh
python scripts/run_validation.py --profile limits-positivity --output-root /tmp/li7-runs
python scripts/check_collinear_block_certificate.py
python scripts/run_validation.py --profile full --output-root /tmp/li7-runs
python scripts/update_report_summary.py --run-dir /tmp/li7-runs/PRINTED-FULL-RUN --output docs/generated-results.md
```

Use the printed run directory for `make_plots.py`; it reads the validated dense-scan payload. A deliberately incomplete or failed run is rejected by the summary generator. The external manuscript and network are not runtime inputs.

## Legacy commands

The original entry points and output options remain available:

```bash
python src/validate_spin32_tmd.py --output results/validation_report.json
python src/gluon_born_response.py --output results/gluon_born_report.json
python examples/reproduce_gluon_grid.py --output results/gluon_born_grid_report.json
```

These commands retain the historical JSON structure with corrected physical-helicity semantics. Use `--legacy-source-label` on the Born CLI only to reproduce the pre-correction indexing. They do not create a run manifest, so a saved JSON file by itself is not current validation evidence. The example wrappers and plotter retain their paths and default arguments; old unlabeled data are rejected for physical-helicity plots. Numerical last digits can vary by platform; compare physical values with tolerances rather than matching the last digit of Ward residuals.
