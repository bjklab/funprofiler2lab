# funprofiler2lab 0.1.0

* First version, with four core functions, following the design of
  sylph2lab:
  `funprofiler_aggregate()`, `funprofiler_timeline()`,
  `funprofiler_heatmap()` and `funprofiler_feature_plot()` (with
  `funprofiler_feature_abundance()` for its values).
* `funprofiler_kegg()` downloads and reads the KEGG Orthology hierarchy
  (`ko00001`), for KO names and pathways.
* Example KO profiles of 18 runs and the run table from BioProject
  PRJNA1556220 (`funprofiler_example()`).
* A pkgdown website, <https://bjklab.github.io/funprofiler2lab/>, built and
  deployed to the `gh-pages` branch by a GitHub Actions workflow on every
  push to `main`.
