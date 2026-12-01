test_that("profiles are read and combined from a directory", {
  files <- list.files(funprofiler_example("profiles"), full.names = TRUE)
  p <- funprofiler_aggregate(funprofiler_example("profiles"))
  expect_s3_class(p, "tbl_df")
  n_rows <- sum(vapply(files, function(f) nrow(utils::read.csv(f)),
                       integer(1)))
  expect_equal(nrow(p), n_rows)
  expect_equal(length(unique(p$sample_id)), length(files))
  expect_equal(names(p)[1:8], c("sample_id", "ko", "k", "scaled", "abundance",
                                "relative_abundance", "ko_label", "ko_id"))
  expect_true(all(grepl("^K[0-9]{5}$", p$ko)))
  expect_true(all(p$k == 11) && all(p$scaled == 1000))
  expect_equal(p$relative_abundance, p$abundance * 100)
  sums <- tapply(p$abundance, p$sample_id, sum)
  expect_equal(as.vector(sums), rep(1, length(sums)), tolerance = 1e-6)
  expect_equal(p$ko_label, p$ko)
  # sorted by sample, then decreasing abundance
  first <- p[p$sample_id == p$sample_id[1], ]
  expect_false(is.unsorted(rev(first$abundance)))
})

test_that("file vectors and data frames give the same result", {
  files <- list.files(funprofiler_example("profiles"), full.names = TRUE)
  from_dir <- funprofiler_aggregate(funprofiler_example("profiles"))
  expect_equal(funprofiler_aggregate(files), from_dir)

  # the sra2lab documentation's way of stacking profiles
  raw <- do.call(rbind, lapply(files, function(f) {
    cbind(run_accession = sub("_k11.*", "", basename(f)),
          utils::read.csv(f))
  }))
  from_df <- funprofiler_aggregate(raw)
  expect_equal(from_df$abundance, from_dir$abundance)
  expect_equal(from_df$sample_id, from_dir$sample_id)
  expect_true(all(is.na(from_df$k)))
})

test_that("k, scaled and sample IDs come from file names", {
  info <- funprofiler2lab:::ko_file_info(c(
    "data/SRR1_k11_scale1000_ko_profiles.csv",
    "x/S-01_k7_scale2000_ko_profiles.csv.gz",
    "out/S-02_ko_profiles.csv",
    "other.csv"
  ))
  expect_equal(info$sample_id, c("SRR1", "S-01", "S-02", "other"))
  expect_equal(info$k, c(11, 7, NA, NA))
  expect_equal(info$scaled, c(1000, 2000, NA, NA))

  info <- funprofiler2lab:::ko_file_info("run/S.1/profile.csv",
                                         "(?<=run/).*?(?=/)")
  expect_equal(info$sample_id, "S.1")
  expect_warning(info <- funprofiler2lab:::ko_file_info("a.csv", "^zzz"),
                 "did not match")
  expect_true(is.na(info$sample_id))
})

test_that("several settings are kept, filtered with k and scaled", {
  dir <- new_tempdir()
  src <- list.files(funprofiler_example("profiles"), full.names = TRUE)[1:2]
  file.copy(src, dir)
  file.copy(src[1], file.path(dir, sub("_k11_", "_k7_", basename(src[1]))))
  expect_message(p <- funprofiler_aggregate(dir), "more than one setting")
  expect_setequal(unique(p$k), c(7, 11))
  expect_error(funprofiler_heatmap(p), "more than one `k`")
  expect_error(funprofiler_feature_abundance(p, "K01990"), "more than one")

  p11 <- funprofiler_aggregate(dir, k = 11)
  expect_equal(unique(p11$k), 11)
  expect_equal(length(unique(p11$sample_id)), 2)
  expect_s3_class(funprofiler_heatmap(p11), "ggplot")
  expect_error(funprofiler_aggregate(dir, k = 15), "No profiles with")
  expect_error(funprofiler_aggregate(dir, k = "11"), "must be NULL or numbers")
})

test_that("empty profiles contribute no rows, with a message", {
  dir <- new_tempdir()
  src <- list.files(funprofiler_example("profiles"), full.names = TRUE)[1]
  file.copy(src, dir)
  writeLines("ko_id,abundance",
             file.path(dir, "EMPTY_k11_scale1000_ko_profiles.csv"))
  expect_message(p <- funprofiler_aggregate(dir), "1 profile\\(s\\) with no KOs")
  expect_false("EMPTY" %in% p$sample_id)
})

test_that("metadata is joined by run accession", {
  p <- funprofiler_aggregate(funprofiler_example("profiles"),
                             metadata = funprofiler_example("runs"))
  expect_false(anyNA(p$host_subject_id))
  expect_equal(unique(p$isolation_source[p$sample_id == "SRR41520873"]),
               "Groin Swab")
})

test_that("unmatched samples are kept with a warning", {
  runs <- utils::read.csv(funprofiler_example("runs"))
  runs <- runs[runs$run_accession != "SRR41520873", ]
  expect_warning(
    p <- funprofiler_aggregate(funprofiler_example("profiles"),
                               metadata = runs),
    "1 sample\\(s\\) have no row"
  )
  expect_true(all(is.na(p$host_subject_id[p$sample_id == "SRR41520873"])))
})

test_that("duplicated metadata rows and bad ids are errors", {
  runs <- utils::read.csv(funprofiler_example("runs"))
  expect_error(funprofiler_aggregate(funprofiler_example("profiles"),
                                     metadata = rbind(runs, runs[1, ])),
               "one row per sample")
  expect_error(funprofiler_aggregate(funprofiler_example("profiles"),
                                     metadata = runs, metadata_id = "nope"),
               "not found")
})

test_that("KEGG annotation is joined, with pathways collapsed per KO", {
  expect_message(
    p <- funprofiler_aggregate(funprofiler_example("profiles"),
                               kegg = mini_kegg()),
    "not found in `kegg`"
  )
  pgi <- p[p$ko == "K01810", ]
  expect_true(nrow(pgi) > 0)
  expect_equal(unique(pgi$ko_symbol), "GPI, pgi")
  expect_equal(unique(pgi$ko_name), "glucose-6-phosphate isomerase")
  expect_equal(unique(pgi$ec), "5.3.1.9")
  expect_equal(unique(pgi$ko_label), "K01810 GPI, pgi")
  # pathway maps only, not the global map
  expect_equal(unique(pgi$pathway),
               "Glycolysis / Gluconeogenesis; Starch and sucrose metabolism")
  expect_equal(unique(pgi$pathway_class), "Carbohydrate metabolism")
  expect_equal(unique(pgi$pathway_category), "Metabolism")
  # BRITE-only KO: named, but no pathway
  abc <- p[p$ko == "K01990", ]
  expect_equal(unique(abc$ko_symbol), "ABC-2.A")
  expect_true(all(is.na(abc$pathway)))
  # not in the fixture
  other <- p[!p$ko %in% c("K00845", "K01810", "K01990", "K07497"), ]
  expect_true(all(is.na(other$ko_name)))
  expect_equal(other$ko_label, other$ko)

  # a data frame from funprofiler_kegg() works the same way
  kegg <- suppressMessages(funprofiler_kegg(mini_kegg()))
  p2 <- suppressMessages(funprofiler_aggregate(funprofiler_example("profiles"),
                                               kegg = kegg))
  expect_equal(p2, p)
})

test_that("bad input is reported", {
  expect_error(funprofiler_aggregate(new_tempdir()), "No funprofiler")
  expect_error(funprofiler_aggregate("no/such/file.csv"), "not found")
  expect_error(funprofiler_aggregate(data.frame(x = 1)), "not found")
  expect_error(funprofiler_aggregate(funprofiler_example("profiles"),
                                     kegg = "no/such.keg"),
               "KEGG file not found")
})
