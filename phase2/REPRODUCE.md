# Reproducing the review

Run commands from the repository root. The production interpreter was Python 3.11 with the Phase I locked dependencies. The second interpreter provides PyMuPDF for digitization and LHAPDF 6.5.5 for independently released grids. The formal and nuclear manifests record versions. The files under `results/phase2/` are already built. Use a fresh checkout or a separate copy for regeneration. Both production workers write atomic files by nuclear fraction and resume completed batches. Start a fresh output directory after changing scientific inputs or quadrature settings. The JAM workload contains 324 cells, three central refinements and 96 members. The native pilot contains 126 model cells and five or six independent refinements per cell. The pilot ran locally. Doubling both grid dimensions multiplies the number of cells by about four at fixed order.

## Inputs

The source archives can be fetched from `https://arxiv.org/src/0807.0323`, `https://arxiv.org/src/2005.02288` and `https://arxiv.org/src/2402.17556`. Unpack each to `../sources/<identifier>/`. The figure reader expects the PDFs and .tex in the corresponding directory with their original basenames. Fetch `https://arxiv.org/pdf/0807.0323` to `../sources/bcr.pdf`. The independently extracted figure points and generated coefficient arrays are included so these downloads are optional for running the constituent calculations. SHA256 values in `provenance.json` identify the actual inputs.

```sh
git clone https://github.com/prokudin/JAMDiFF_library ../JAMDiFF_library
git -C ../JAMDiFF_library checkout --detach 2d601943b003ab03d261d492b565c1ebf54d07cc
git clone https://github.com/QCDHUB/jam3dlib ../sources/jam3dlib
git -C ../sources/jam3dlib checkout --detach 29b4b3515c429512ab7cdbc1db6ebc3ff2b741dc
git clone https://github.com/pitonyak25/jam3d_dev_lib ../sources/jam3d-current
git -C ../sources/jam3d-current checkout --detach 3717fe101f6d7d4fb403c7256e3ca10de57b3e5f
lhapdf install NNPDF40_nlo_as_01180
```

BDSSV24-NLO uses the authors' data-version 1 release. The required file pattern is `BDSSV24-NLO_0000.dat` through `0600.dat` plus the .info file. Obtain the grids from the release associated with [BDSSV24](https://arxiv.org/abs/2407.11635). The LHAPDF set index supplies NNPDF4.0. Input manifests record checksums for every consumed grid. Third-party grid redistribution is unnecessary.

## Commands executed for the scientific runs

The following assignments reproduce the paths used on the review machine. Replace them with local paths on another system. Create `../evidence` first. In a fresh regeneration checkout move the shipped Phase II outputs aside and create the empty output root before starting.

```sh
PY=python
LHAPY=python
JAM=../JAMDiFF_library
BD="$(lhapdf-config --datadir)/BDSSV24-NLO"
NN="$(lhapdf-config --datadir)/NNPDF40_nlo_as_01180"
export PYTHONPATH=src:.
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p ../evidence results/phase2
"$PY" scripts/run_validation.py --profile full --output-root ../evidence/formal
"$PY" -m unittest discover -s tests -v
"$PY" -m nuclear_model.validate --profile nuclear_model --jam-repo "$JAM" --review results/nuclear_model/review --output-root ../evidence/phaseI
"$PY" -m phase2.coefficients ../sources/2402.17556/draft_final.tex phase2/pvglue24.json
"$LHAPY" -m phase2.digitize ../sources
"$PY" -m phase2.source_checks
"$PY" -m phase2.validate
"$PY" -m phase2.production --jam-repo "$JAM"
"$PY" -m phase2.native_grid
"$PY" -m phase2.studies "$JAM"
"$PY" -m phase2.moment_check "$JAM"
"$PY" -m phase2.attribution "$JAM"
"$LHAPY" -m phase2.alternative "$BD" "$NN"
"$LHAPY" -m phase2.alternative_audit "$BD" "$NN"
"$PY" -m phase2.jam3d ../sources/jam3dlib
"$LHAPY" -m phase2.spin_fits ../sources/jam3d-current/LHAPDF_tables
"$PY" -m phase2.report
```

## Independent validation

The direct path uses positive Gauss–Legendre weights in lab momentum and polar cosine, a periodic azimuth sum and physical fraction boundaries. The angular polynomial is built from all 16 target-density coordinates including complex coherences. The optimized Phase I path integrates shifted Cartesian Gaussians. The independent minimal path integrates the azimuth with scaled modified Bessel functions and transverse momentum with Gauss–Laguerre nodes, splitting longitudinal panels at the input PDF knots. Across both staples and all modes and benchmark kinematics, the largest direct/optimized weighted discrepancy is (2.38×10^{-9} f_{00}). The maximum relative discrepancy for fixture magnitudes above (10^{-7} f_{00}) is (2.58×10^{-7}). Fourier prediction at an unseen azimuth and independent formal helicity reconstruction agree within (1.6×10^{-11} f_{00}). Full evidence and numerical errors for individual tests are in the certification JSON.

The generic nuclear density uses one flux factor (1/y). A wrong flux, omitted recoil, wrong polarization transpose or wrong staple/color map produces a measured negative-control discrepancy. At zero transverse momentum the largest forbidden harmonic in the fixture is (3.3×10^{-18}f_{00}). At positive small momentum, resolved slopes and mass-rescaling residuals are in `small_k.csv`. Baseline tests exercise the analytic highest-rank quark/gluon examples and independent CG versus Cartesian spin densities. The sets of tests recorded here apply to the supplied inputs and approximations.

For reproducibility from an unpacked ZIP, run `shasum -a 256 -c SHA256SUMS` from its root. The main regression suite has tests that inspect Git metadata and clone the repository. Run those in a Git checkout at the recorded revision. Numerical plots and tables can be regenerated in an unpacked archive with the pinned external inputs.
