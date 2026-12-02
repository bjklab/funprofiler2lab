# funprofiler2lab 0.1.1

* `funprofiler_heatmap()` gains `feature_label_wrap` (`TRUE` by default),
  which wraps feature labels longer than 40 characters, such as KEGG's
  longer pathway names, onto two lines. This leaves more of the plot's width
  for the tiles, so that narrow panels' labels and the sample labels fit.
  Set it to `FALSE` to keep each label on one line.
* Panel labels in `funprofiler_heatmap()` wrap, so they fit narrow panels.
* The pathway heatmaps in `vignette("funprofiler-heatmap")` are taller, to
  fit the two-line labels.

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
