test_that("funprofiler_heatmap() aggregates, ranks and transforms", {
  p <- example_profiles()
  n_samples <- length(unique(p$sample_id))
  g <- funprofiler_heatmap(p, group = "isolation_source", top_n = 10)
  expect_s3_class(g, "ggplot")
  expect_equal(nlevels(g$data$feature), 10)
  expect_equal(nrow(g$data), n_samples * 10)
  expect_silent(ggplot2::ggplot_build(g))
  # the most abundant KO on average is on top
  means <- sort(tapply(p$relative_abundance, p$ko, sum) / n_samples,
                decreasing = TRUE)
  expect_equal(rev(levels(g$data$feature))[1], names(means)[1])

  g <- funprofiler_heatmap(p, transform = "clr", cluster = "both",
                           group = "isolation_source")
  expect_false(anyNA(g$data$value))
  expect_silent(ggplot2::ggplot_build(g))

  g <- funprofiler_heatmap(p, transform = "log10", top_n = Inf)
  expect_equal(nlevels(g$data$feature), length(unique(p$ko)))
  expect_true(anyNA(g$data$value))      # undetected KOs

  expect_error(funprofiler_heatmap(p, group = "nope"), "not found")
  expect_error(funprofiler_heatmap(p, top_n = 0), "positive number")
})

test_that("funprofiler_heatmap() splits pathways and labels KOs", {
  d <- toy_cohort()
  g <- funprofiler_heatmap(d, feature = "pathway")
  expect_setequal(levels(g$data$feature),
                  c("Glycolysis / Gluconeogenesis", "Galactose metabolism",
                    "Unassigned"))
  # a KO counts towards each of its pathways
  a1 <- g$data[g$data$sample == "a1", ]
  expect_equal(a1$abundance[a1$feature == "Galactose metabolism"], 10)
  expect_equal(a1$abundance[a1$feature == "Glycolysis / Gluconeogenesis"], 10)
  expect_equal(a1$abundance[a1$feature == "Unassigned"], 90)

  g <- funprofiler_heatmap(d, feature = "pathway", show_unassigned = FALSE,
                           transform = "clr", pseudocount = 0.1)
  expect_false("Unassigned" %in% levels(g$data$feature))
  # the hidden row still counts in the CLR
  a1 <- g$data[g$data$sample == "a1", ]
  expect_equal(a1$value[a1$feature == "Galactose metabolism"],
               log(10) - mean(log(c(10, 10, 90))))

  # no splitting: the whole string is one feature
  g <- funprofiler_heatmap(d, feature = "pathway", split = FALSE)
  expect_equal(nlevels(g$data$feature), 2)

  # KO labels from ko_label
  d$ko_label <- paste(d$ko, ifelse(d$ko == "K00845", "glk", "ABC-2.A"))
  g <- funprofiler_heatmap(d)
  b <- ggplot2::ggplot_build(g)
  labels <- b$layout$panel_params[[1]]$y$get_labels()
  expect_setequal(labels, c("K00845 glk", "K01990 ABC-2.A"))

  d$ko_label[1] <- "other"
  expect_error(funprofiler_heatmap(d), "one value per feature")
})
