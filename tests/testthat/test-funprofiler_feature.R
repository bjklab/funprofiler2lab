test_that("funprofiler_feature_abundance() sums matches and fills zeros", {
  d <- toy_cohort()
  d <- d[!(d$sample_id == "b1" & d$ko == "K00845"), ]
  out <- funprofiler_feature_abundance(d, "K00845",
                                       keep = c("subject", "group"),
                                       clr = TRUE, pseudocount = 0.1)
  expect_equal(out$sample_id, c("a1", "a2", "b1", "b2", "c1"))
  expect_equal(out$abundance, c(10, 0.5, 0, 1, 20))
  expect_equal(out$n_kos, c(1, 1, 0, 1, 1))
  expect_equal(out$clr[1], log(10) - mean(log(c(10, 90))))
  expect_equal(out$clr[3], log(0.1) - mean(log(c(0.1, 50))))
  expect_warning(funprofiler_feature_abundance(d, "K99999"), "matched no KOs")
  expect_error(funprofiler_feature_abundance(d, "K01990", keep = "ko"),
               "one value per sample")
})

test_that("pathways match any of a KO's pathways, counting each KO once", {
  d <- toy_cohort()
  out <- funprofiler_feature_abundance(d, "metabolism|glycolysis",
                                       level = "pathway")
  expect_equal(out$abundance, c(10, 0.5, 50, 1, 20))
  expect_equal(out$n_kos, rep(1L, 5))
  out <- funprofiler_feature_abundance(d, "Galactose metabolism",
                                       level = "pathway", fixed = TRUE)
  expect_equal(out$abundance, c(10, 0.5, 50, 1, 20))
  expect_warning(funprofiler_feature_abundance(d, "galactose metabolism",
                                               level = "pathway",
                                               fixed = TRUE),
                 "matched no KOs")
})

test_that("funprofiler_feature_plot() draws each layout", {
  d <- toy_cohort()
  g <- funprofiler_feature_plot(d, "K00845", group = "group")
  expect_s3_class(g, "ggplot")
  expect_match(g$labels$y, "relative abundance \\(%\\)")
  expect_silent(ggplot2::ggplot_build(g))

  g <- funprofiler_feature_plot(d, "K00845", subject = "subject",
                                group = "group")
  expect_equal(levels(g$data$.x), c("Sample 1", "Sample 2"))
  expect_silent(ggplot2::ggplot_build(g))

  expect_message(
    g <- funprofiler_feature_plot(d, "K00845", subject = "subject",
                                  group = "group", time = "collection_date",
                                  type = "change"),
    "single sample"
  )
  expect_equal(sort(g$data$.change), c(-49, -9.5))
  expect_match(g$labels$y, "percentage points")

  expect_message(
    g <- funprofiler_feature_plot(d, "K00845", subject = "subject",
                                  group = "group", clr = TRUE, type = "both"),
    "single sample"
  )
  expect_s3_class(g, "patchwork")

  single <- d[d$sample_id %in% c("a1", "c1"), ]
  expect_error(
    suppressMessages(funprofiler_feature_plot(single, "K00845",
                                              subject = "subject",
                                              type = "change")),
    "No subject has more than one sample"
  )
})

test_that("labels are escaped for markdown and optionally italic", {
  d <- toy_cohort()
  g <- funprofiler_feature_plot(d, "K00845", label = "glk_1")
  expect_match(g$labels$y, "glk\\\\_1", fixed = FALSE)
  g <- funprofiler_feature_plot(d, "K00845", label = "glk", italic = TRUE)
  expect_match(g$labels$y, "*glk*", fixed = TRUE)
})
