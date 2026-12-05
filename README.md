# matuncert

**Quantifying and propagating matrix uncertainty in public RNA-seq effect reuse**

matuncert v0.3.0 is an R package for matched-library matrix audits, empirical discrepancy calibration and sensitivity analyses for public RNA-seq effects. Its functions address effect disagreement, signed threshold retention, paired recruitment planning and evidence synthesis under specified assumptions. The manuscript benchmark evaluates observed discrepancies under shared scoring definitions. A prospective single-matrix workflow requires separate validation.

## Install the archived source

    R CMD INSTALL dist/matuncert_0.3.0.tar.gz

The source tarball includes the tests and both vignettes. A clean Linux check of these bytes used R 4.5.1, with vignette checking and rebuilding enabled and PDF manual generation disabled. The package requires R 4.1 or later. Use help(package = "matuncert") to browse the exported functions.

## Reproduce the core manuscript analyses

The release accompanies *The quantitative reuse of public RNA-seq effects depends on the intended decision*. The executable commands, input requirements and expected outputs are in [the reproducibility guide](reproducibility/README.md). The guide covers the ARROW paired audit, the UC and AD workflow comparisons, the nested study-held-out benchmark and the Gaussian shared-offset simulations.

Supplementary Data 7 accompanies the manuscript and provides analysis inputs, fold-level outputs and validation records. The scripts in this repository use those files and the public recount3 resources identified in the guide.

## Licence and citation

The R package is distributed under the MIT licence in [LICENSE.md](LICENSE.md). Use [CITATION.cff](CITATION.cff) to cite this software release.
