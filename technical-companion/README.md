# Spin-3/2 TMD conventions, response catalogs and checks

Brandon B. Le and Dustin Keller, University of Virginia, December 3, 2026.

The [technical companion (PDF)](technical_companion.pdf) gives the spin and tensor conventions, the quark SIDIS and Drell–Yan response catalogs, the gluon Born calculation, and checks of positivity and collinear limits. The [numerical model specification](../octupole/physics.md) defines the nuclear convolution, rescattering interaction and spectral limits used for the [lithium-7 distributions](../docs/li7-model.md).

## Build the report

With TeX Live and REVTeX 4.2 installed, run these commands in this directory. The [source](technical_companion.tex), [bibliography](references.bib), prebuilt bibliography, and two figures are included. Verify the supplied files with `shasum -a 256 -c SHA256SUMS`.

```sh
pdflatex -halt-on-error technical_companion.tex
bibtex technical_companion
pdflatex -halt-on-error technical_companion.tex
pdflatex -halt-on-error technical_companion.tex
```
