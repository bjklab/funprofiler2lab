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

test_that("funprofiler_heatmap() wraps long labels unless feature_label_wrap = FALSE", {
  long <- "Biosynthesis of siderophore group nonribosomal peptides"
  d <- tibble::tibble(sample_id = c("A", "A", "B"),
                      pathway = c(long, "Ribosome", "Ribosome"),
                      relative_abundance = c(5, 10, 20))
  y_labels <- function(p) {
    sc <- ggplot2::ggplot_build(p)$layout$panel_scales_y[[1]]
    sc$get_labels()
  }

  labs <- y_labels(funprofiler_heatmap(d, feature = "pathway"))
  expect_true(paste(strwrap(long, 41), collapse = "\n") %in% labs)
  expect_true("Ribosome" %in% labs)
  expect_true(all(nchar(unlist(strsplit(labs, "\n"))) <= 40))
  expect_true(all(lengths(strsplit(labs, "\n")) <= 2))

  labs <- y_labels(funprofiler_heatmap(d, feature = "pathway",
                                       feature_label_wrap = FALSE))
  expect_true(long %in% labs)

  # feature_label is wrapped too
  d$short <- ifelse(d$pathway == long, paste(long, "(map01053)"), d$pathway)
  labs <- y_labels(funprofiler_heatmap(d, feature = "pathway", split = FALSE,
                                       feature_label = "short"))
  expect_true(any(grepl("\n.*\\(map01053\\)$", labs)))
  expect_false(paste(long, "(map01053)") %in% labs)

  expect_error(funprofiler_heatmap(d, feature_label_wrap = NA), "TRUE or FALSE")
})

test_that("wrap_label() leaves short labels, NAs and long words alone", {
  expect_equal(wrap_label(c("K00845 glk", NA), 40), c("K00845 glk", NA))
  w <- paste(rep("x", 50), collapse = "")
  expect_equal(wrap_label(w, 40), w)
  expect_equal(wrap_label("aaa bbb ccc", 7), "aaa bbb\nccc")

  # never more than two lines: wider lines instead
  lbl <- paste("Biosynthesis of 12-, 14- and 16-membered macrolides and",
               "other polyketide antibiotics")
  w <- strsplit(wrap_label(lbl, 40), "\n")[[1]]
  expect_length(w, 2)
  expect_equal(paste(w, collapse = " "), lbl)
  expect_length(strsplit(wrap_label(lbl, 20, max_lines = 3), "\n")[[1]], 3)
})
