#' funprofiler2lab: aggregate and visualize funprofiler functional profiles
#'
#' funprofiler2lab picks up where the funprofiler functions of
#' [sra2lab](https://github.com/bjklab/sra2lab) (`funprofiler_runs()`,
#' `funprofiler_stream()`, `funprofiler_local()`) leave off. Its four core
#' functions are:
#' \describe{
#'   \item{[funprofiler_aggregate()]}{read and combine the per-sample
#'     `*_ko_profiles.csv` files, and join them to sample metadata (such as
#'     the run table from `sra2lab::get_bioproject_runs()`) and KEGG
#'     annotation (from [funprofiler_kegg()]).}
#'   \item{[funprofiler_timeline()]}{plot the cohort's sampling timeline: one
#'     row per subject, one point per sample.}
#'   \item{[funprofiler_heatmap()]}{plot a samples x functions abundance
#'     heatmap, of KOs or of KEGG pathways.}
#'   \item{[funprofiler_feature_plot()]}{plot the abundance of one KO or
#'     pathway across samples, subjects and groups, optionally
#'     CLR-transformed. The values behind it come from
#'     [funprofiler_feature_abundance()].}
#' }
#'
#' Example KO profiles from 18 SRA runs of BioProject PRJNA1556220 and the
#' BioProject's run table are installed with the package; see
#' [funprofiler_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data %||%
NULL

#' Paths to the example data installed with funprofiler2lab
#'
#' funprofiler2lab ships the KEGG Orthology (KO) profiles of 18 SRA runs from
#' BioProject [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220)
#' (skin, stool and perirectal swabs from 7 subjects, five of them sampled 2
#' to 6 times), made with `sra2lab::funprofiler_runs()` against the pre-built
#' KEGG KO sketches (`KOs_sketched_scaled_1000.sig.zip`, protein k = 11,
#' scaled = 1000), and the run table for all 67 runs of the BioProject, as
#' made by `sra2lab::get_bioproject_runs()`. They are the same runs as the
#' example data of the sylph2lab package.
#'
#' KEGG annotation is not included, because KEGG data may not be
#' redistributed; download it with [funprofiler_kegg()].
#'
#' @param which `"profiles"` for the directory of `*_ko_profiles.csv` files,
#'   or `"runs"` for the run table (CSV).
#' @return A file path.
#' @export
#' @examples
#' funprofiler_example("profiles")
#' list.files(funprofiler_example("profiles"))
#' funprofiler_example("runs")
funprofiler_example <- function(which = c("profiles", "runs")) {
  which <- match.arg(which)
  switch(which,
    profiles = system.file("extdata", "funprofiler",
                           package = "funprofiler2lab", mustWork = TRUE),
    runs = system.file("extdata", "PRJNA1556220_runs.csv",
                       package = "funprofiler2lab", mustWork = TRUE)
  )
}
