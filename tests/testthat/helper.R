example_profiles <- function() {
  suppressWarnings(funprofiler_aggregate(funprofiler_example("profiles"),
                                         metadata = funprofiler_example("runs")))
}

mini_kegg <- function() test_path("fixtures", "ko00001_mini.keg")

# A tiny two-sample-per-subject cohort, in the shape of
# funprofiler_aggregate()'s output.
toy_cohort <- function() {
  tibble::tibble(
    sample_id = rep(c("a1", "a2", "b1", "b2", "c1"), each = 2),
    subject = rep(c("A", "A", "B", "B", "C"), each = 2),
    group = rep(c("case", "case", "control", "control", "control"), each = 2),
    collection_date = rep(c("2025-01-01", "2025-01-08", "2025-02-01",
                            "2025-03-01", "2025-01-15"), each = 2),
    ko = rep(c("K00845", "K01990"), 5),
    pathway = rep(c("Glycolysis / Gluconeogenesis; Galactose metabolism",
                    NA), 5),
    relative_abundance = c(10, 90, 0.5, 99.5, 50, 50, 1, 99, 20, 80)
  )
}

new_tempdir <- function() {
  d <- tempfile("funprofiler2lab-")
  dir.create(d)
  d
}
