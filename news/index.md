# Changelog

## funprofiler2lab 0.1.0

- First version, with four core functions, following the design of
  sylph2lab:
  [`funprofiler_aggregate()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_aggregate.md),
  [`funprofiler_timeline()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_timeline.md),
  [`funprofiler_heatmap()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_heatmap.md)
  and
  [`funprofiler_feature_plot()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_feature_plot.md)
  (with
  [`funprofiler_feature_abundance()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_feature_abundance.md)
  for its values).
- [`funprofiler_kegg()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_kegg.md)
  downloads and reads the KEGG Orthology hierarchy (`ko00001`), for KO
  names and pathways.
- Example KO profiles of 18 runs and the run table from BioProject
  PRJNA1556220
  ([`funprofiler_example()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_example.md)).
- A pkgdown website, <https://bjklab.github.io/funprofiler2lab/>, built
  and deployed to the `gh-pages` branch by a GitHub Actions workflow on
  every push to `main`.
