# funprofiler2lab: aggregate and visualize funprofiler functional profiles

funprofiler2lab picks up where the funprofiler functions of
[sra2lab](https://github.com/bjklab/sra2lab) (`funprofiler_runs()`,
`funprofiler_stream()`, `funprofiler_local()`) leave off. Its four core
functions are:

- [`funprofiler_aggregate()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_aggregate.md):

  read and combine the per-sample `*_ko_profiles.csv` files, and join
  them to sample metadata (such as the run table from
  `sra2lab::get_bioproject_runs()`) and KEGG annotation (from
  [`funprofiler_kegg()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_kegg.md)).

- [`funprofiler_timeline()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_timeline.md):

  plot the cohort's sampling timeline: one row per subject, one point
  per sample.

- [`funprofiler_heatmap()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_heatmap.md):

  plot a samples x functions abundance heatmap, of KOs or of KEGG
  pathways.

- [`funprofiler_feature_plot()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_feature_plot.md):

  plot the abundance of one KO or pathway across samples, subjects and
  groups, optionally CLR-transformed. The values behind it come from
  [`funprofiler_feature_abundance()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_feature_abundance.md).

## Details

Example KO profiles from 18 SRA runs of BioProject PRJNA1556220 and the
BioProject's run table are installed with the package; see
[`funprofiler_example()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_example.md).

## See also

Useful links:

- <https://bjklab.github.io/funprofiler2lab/>

- <https://github.com/bjklab/funprofiler2lab>

- Report bugs at <https://github.com/bjklab/funprofiler2lab/issues>

## Author

**Maintainer**: Brendan J. Kelly <brendank@upenn.edu>

Authors:

- Brendan J. Kelly <brendank@upenn.edu>
