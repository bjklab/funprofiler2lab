# Paths to the example data installed with funprofiler2lab

funprofiler2lab ships the KEGG Orthology (KO) profiles of 18 SRA runs
from BioProject
[PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin,
stool and perirectal swabs from 7 subjects, five of them sampled 2 to 6
times), made with `sra2lab::funprofiler_runs()` against the pre-built
KEGG KO sketches (`KOs_sketched_scaled_1000.sig.zip`, protein k = 11,
scaled = 1000), and the run table for all 67 runs of the BioProject, as
made by `sra2lab::get_bioproject_runs()`. They are the same runs as the
example data of the sylph2lab package.

## Usage

``` r
funprofiler_example(which = c("profiles", "runs"))
```

## Arguments

- which:

  `"profiles"` for the directory of `*_ko_profiles.csv` files, or
  `"runs"` for the run table (CSV).

## Value

A file path.

## Details

KEGG annotation is not included, because KEGG data may not be
redistributed; download it with
[`funprofiler_kegg()`](https://bjklab.github.io/funprofiler2lab/reference/funprofiler_kegg.md).

## Examples

``` r
funprofiler_example("profiles")
#> [1] "/home/runner/work/_temp/Library/funprofiler2lab/extdata/funprofiler"
list.files(funprofiler_example("profiles"))
#>  [1] "SRR41520862_k11_scale1000_ko_profiles.csv"
#>  [2] "SRR41520863_k11_scale1000_ko_profiles.csv"
#>  [3] "SRR41520865_k11_scale1000_ko_profiles.csv"
#>  [4] "SRR41520867_k11_scale1000_ko_profiles.csv"
#>  [5] "SRR41520868_k11_scale1000_ko_profiles.csv"
#>  [6] "SRR41520869_k11_scale1000_ko_profiles.csv"
#>  [7] "SRR41520870_k11_scale1000_ko_profiles.csv"
#>  [8] "SRR41520873_k11_scale1000_ko_profiles.csv"
#>  [9] "SRR41520874_k11_scale1000_ko_profiles.csv"
#> [10] "SRR41520876_k11_scale1000_ko_profiles.csv"
#> [11] "SRR41520878_k11_scale1000_ko_profiles.csv"
#> [12] "SRR41520879_k11_scale1000_ko_profiles.csv"
#> [13] "SRR41520882_k11_scale1000_ko_profiles.csv"
#> [14] "SRR41520884_k11_scale1000_ko_profiles.csv"
#> [15] "SRR41520894_k11_scale1000_ko_profiles.csv"
#> [16] "SRR41520897_k11_scale1000_ko_profiles.csv"
#> [17] "SRR41520902_k11_scale1000_ko_profiles.csv"
#> [18] "SRR41520919_k11_scale1000_ko_profiles.csv"
funprofiler_example("runs")
#> [1] "/home/runner/work/_temp/Library/funprofiler2lab/extdata/PRJNA1556220_runs.csv"
```
