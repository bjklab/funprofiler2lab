#' Plot a heatmap of funprofiler KO or pathway abundances
#'
#' Draws a samples x functions heatmap with [ggplot2::geom_tile()].
#' Abundances are first summed within each sample at the chosen `feature`
#' level (each KO, or all KOs of a KEGG pathway, pathway class or category),
#' and the `top_n` features with the highest mean abundance across samples
#' are shown.
#'
#' **Pathways.** After [funprofiler_aggregate()] with `kegg`, `feature` can be
#' `"pathway"`, `"pathway_class"` or `"pathway_category"`. These columns list
#' all of a KO's pathways (separated by `"; "`), and a KO counts towards each
#' of them, so a pathway's abundance is the summed abundance of its KOs found
#' in the sample. Because KOs are shared between pathways, pathway abundances
#' of a sample add up to more than 100%. KOs in no pathway are shown as
#' `"Unassigned"`; hide that row with `show_unassigned = FALSE` (it still
#' counts in the CLR), or filter `data` (e.g. `!is.na(data$pathway)`) to drop
#' those KOs altogether.
#'
#' `transform` sets what the tiles show:
#' \describe{
#'   \item{`"none"`}{the abundance (%). Features not detected in a sample are
#'     drawn in grey.}
#'   \item{`"log10"`}{log10 of the abundance. Features not detected in a
#'     sample are drawn in grey.}
#'   \item{`"clr"`}{the centred log-ratio (CLR) of the abundance, computed
#'     per sample over *all* features at `feature` (not only the `top_n`
#'     shown), after replacing zeros with `pseudocount`. Undetected features
#'     get a (low) CLR value rather than grey.}
#' }
#'
#' @param data A data frame from [funprofiler_aggregate()], or any data frame
#'   with sample, feature and abundance columns, one row per sample and KO,
#'   with a single profile per sample.
#' @param feature Column to aggregate and label the rows by: `"ko"` (the
#'   default), or with KEGG annotation `"pathway"`, `"pathway_class"` or
#'   `"pathway_category"`; any other column works too. Missing values are
#'   shown as `"Unassigned"`.
#' @param abundance Abundance column: `"relative_abundance"` (%, the
#'   default) or `"abundance"` (proportion).
#' @param sample Column identifying the sample. Defaults to `"sample_id"`.
#' @param group Optional column of sample groups (e.g. `"isolation_source"`
#'   or `"host_subject_id"`). Samples are split into side-by-side panels by
#'   group.
#' @param sample_label Optional column to label the samples with on the x
#'   axis, instead of `sample`. It must have one value per sample.
#' @param feature_label Optional column to label the features with on the y
#'   axis, with one value per feature. Defaults to `"ko_label"` (e.g.
#'   `"K00845 glk"`) when `feature = "ko"` and that column exists.
#' @param feature_label_wrap If `TRUE` (the default), feature labels on the
#'   y axis that are longer than 40 characters, such as KEGG's longer
#'   pathway names ("Biosynthesis of siderophore group nonribosomal
#'   peptides") or KOs with many gene symbols, are wrapped onto two lines
#'   (at about 40 characters, or wider for labels too long to fit two lines
#'   of 40). This leaves more of the plot's width for the tiles, so that
#'   narrow panels and sample labels fit, but two-line labels need taller
#'   rows: if neighbouring labels overlap, make the plot taller. `FALSE`
#'   keeps each label on one line. Applies to any `feature`, and to
#'   `feature_label`.
#' @param top_n Number of features to show, those with the highest mean
#'   abundance across samples. `Inf` shows all.
#' @param transform `"none"`, `"log10"` or `"clr"`; see Details.
#' @param pseudocount Value that replaces zeros before the CLR transform.
#'   Defaults to half the smallest non-zero summed abundance.
#' @param cluster Order features and/or samples by hierarchical clustering
#'   ([stats::hclust()] on Euclidean distances of the plotted values):
#'   `"none"` (the default), `"features"`, `"samples"` or `"both"`.
#'   Unclustered features are ordered by mean abundance, and unclustered
#'   samples as they appear in `data`. With `group`, samples are clustered
#'   within each panel.
#' @param split Separator of multiple values in a `feature` cell, each of
#'   which gets the KO's abundance. `NULL` (the default) uses `"; "` for
#'   `"pathway"`, `"pathway_class"` and `"pathway_category"` and no splitting
#'   otherwise; `FALSE` never splits.
#' @param show_unassigned If `FALSE`, the `"Unassigned"` row (KOs with a
#'   missing `feature`, e.g. in no KEGG pathway) is not shown, though it is
#'   still part of each sample's composition for the CLR.
#' @param palette A viridis palette option for the fill scale.
#'
#' @return A ggplot object. The plotted values are in its `data` element,
#'   with columns `sample`, `feature`, `abundance` and `value`.
#' @seealso [funprofiler_aggregate()] to make `data`, and
#'   [funprofiler_feature_plot()] to focus on a single KO or pathway.
#' @export
#' @examples
#' profiles <- funprofiler_aggregate(funprofiler_example("profiles"),
#'                                   metadata = funprofiler_example("runs"))
#'
#' funprofiler_heatmap(profiles, group = "isolation_source")
#'
#' # CLR-transformed, clustered, samples labelled by subject
#' profiles$label <- paste(profiles$host_subject_id, profiles$sample_id)
#' funprofiler_heatmap(profiles, transform = "clr", sample_label = "label",
#'                     cluster = "both")
#'
#' \dontrun{
#' # KEGG pathways
#' profiles <- funprofiler_aggregate(
#'   funprofiler_example("profiles"), metadata = funprofiler_example("runs"),
#'   kegg = funprofiler_kegg("data/kegg/ko00001.keg")
#' )
#' funprofiler_heatmap(profiles, feature = "pathway", top_n = 25,
#'                     transform = "log10", group = "isolation_source")
#' }
funprofiler_heatmap <- function(data, feature = "ko",
                                abundance = "relative_abundance",
                                sample = "sample_id", group = NULL,
                                sample_label = NULL, feature_label = NULL,
                                feature_label_wrap = TRUE, top_n = 30,
                                transform = c("none", "log10", "clr"),
                                pseudocount = NULL,
                                cluster = c("none", "features", "samples",
                                            "both"),
                                split = NULL, show_unassigned = TRUE,
                                palette = "viridis") {
  check_data(data)
  check_flag(feature_label_wrap, "feature_label_wrap")
  for (arg in c("feature", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_string(group, "group", null_ok = TRUE)
  check_string(sample_label, "sample_label", null_ok = TRUE)
  if (is.null(feature_label) && feature == "ko" &&
      "ko_label" %in% names(data)) {
    feature_label <- "ko_label"
  }
  check_string(feature_label, "feature_label", null_ok = TRUE)
  check_cols(data, list(feature, abundance, sample, group, sample_label,
                        feature_label))
  transform <- match.arg(transform)
  cluster <- match.arg(cluster)
  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n < 1) {
    stop("`top_n` must be a positive number.", call. = FALSE)
  }
  check_flag(show_unassigned, "show_unassigned")
  check_one_profile(data, sample)
  split <- feature_split(feature, split)

  long <- tibble::tibble(
    sample = as.character(data[[sample]]),
    feature = as.character(data[[feature]]),
    abundance = as.numeric(data[[abundance]]),
    label = if (is.null(feature_label)) NA_character_ else
      as.character(data[[feature_label]])
  )
  long <- long[!is.na(long$sample), ]
  if (nrow(long) == 0) stop("`data` has no rows to plot.", call. = FALSE)
  long <- split_features(long, split)

  m <- long_to_matrix(long, "sample", "feature", "abundance")

  # values to plot, over all features
  values <- switch(transform,
    none = replace(m, m <= 0, NA),
    log10 = replace(log10(m), m <= 0, NA),
    clr = {
      if (is.null(pseudocount)) pseudocount <- default_pseudocount(m)
      clr_rows(m, pseudocount)
    }
  )

  means <- colMeans(m)
  features <- names(sort(means, decreasing = TRUE))
  if (!show_unassigned) features <- setdiff(features, "Unassigned")
  if (length(features) == 0) {
    stop("No features to show besides \"Unassigned\".", call. = FALSE)
  }
  features <- utils::head(features, min(top_n, length(features)))
  m <- m[, features, drop = FALSE]
  values <- values[, features, drop = FALSE]

  # sample groups and labels, one per sample
  sample_info <- tibble::tibble(sample = rownames(m))
  extra <- unique(c(group, sample_label))
  if (length(extra) > 0) {
    info <- dplyr::distinct(tibble::tibble(
      sample = as.character(data[[sample]]),
      !!!lapply(stats::setNames(extra, extra),
                function(col) as.character(data[[col]]))
    ))
    if (anyDuplicated(info$sample)) {
      stop("`group` and `sample_label` must have one value per sample.",
           call. = FALSE)
    }
    sample_info <- dplyr::left_join(sample_info, info, by = "sample")
  }

  # orders
  filled <- values
  filled[is.na(filled)] <- if (transform == "clr") 0 else
    min(values, na.rm = TRUE) - 1
  feature_order <- if (cluster %in% c("features", "both") && ncol(m) > 2) {
    features[stats::hclust(stats::dist(t(filled)))$order]
  } else {
    features
  }
  sample_order <- rownames(m)
  if (cluster %in% c("samples", "both")) {
    groups <- if (is.null(group)) rep("all", nrow(m)) else
      sample_info[[group]]
    sample_order <- unlist(lapply(split(rownames(m), groups), function(s) {
      if (length(s) > 2) {
        s[stats::hclust(stats::dist(filled[s, , drop = FALSE]))$order]
      } else {
        s
      }
    }), use.names = FALSE)
  }

  plot_data <- tibble::tibble(
    sample = rep(rownames(m), times = ncol(m)),
    feature = rep(colnames(m), each = nrow(m)),
    abundance = as.vector(m),
    value = as.vector(values)
  )
  plot_data <- dplyr::left_join(plot_data, sample_info, by = "sample")
  plot_data$feature <- factor(plot_data$feature, levels = rev(feature_order))
  plot_data$sample <- factor(plot_data$sample, levels = sample_order)

  x_labels <- ggplot2::waiver()
  if (!is.null(sample_label)) {
    x_labels <- stats::setNames(sample_info[[sample_label]],
                                sample_info$sample)
  }
  y_labels <- function(x) x
  if (!is.null(feature_label)) {
    labs_tab <- dplyr::distinct(long[!is.na(long$label),
                                     c("feature", "label")])
    if (anyDuplicated(labs_tab$feature)) {
      stop("`feature_label` must have one value per feature.", call. = FALSE)
    }
    label_map <- stats::setNames(labs_tab$label, labs_tab$feature)
    y_labels <- function(x) {
      lab <- unname(label_map[x])
      ifelse(is.na(lab), x, lab)
    }
  }
  if (feature_label_wrap) {
    unwrapped <- y_labels
    y_labels <- function(x) wrap_label(unwrapped(x), width = 40)
  }
  fill_label <- switch(transform,
    none = abundance_title(abundance),
    log10 = paste0("log10 ", tolower(abundance_label(abundance))),
    clr = paste0(abundance_label(abundance), "\n(CLR)")
  )

  p <- ggplot2::ggplot(plot_data,
                       ggplot2::aes(x = .data$sample, y = .data$feature,
                                    fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_viridis_c(option = palette, na.value = "grey92") +
    ggplot2::scale_x_discrete(labels = x_labels, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = y_labels, expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL, fill = fill_label) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                          colour = "black"),
      axis.text.y = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "white"),
      legend.position = "right"
    )
  if (!is.null(group)) {
    p <- p + ggplot2::facet_grid(
      cols = ggplot2::vars(.data[[group]]), scales = "free_x",
      space = "free_x", labeller = ggplot2::label_wrap_gen(width = 10)
    )
  }
  p
}

# Internal helpers ---------------------------------------------------------

# Wraps labels longer than `width` characters at spaces onto two lines (or
# `max_lines`). Labels that would need more lines at `width` are wrapped
# more widely instead, so no label has more than `max_lines` lines. A label
# with no space to break at is left whole.
wrap_label <- function(x, width = 40, max_lines = 2) {
  vapply(x, function(s) {
    if (is.na(s) || nchar(s) <= width) return(s)
    w <- width
    repeat {
      # strwrap() keeps lines shorter than its `width`; allow `w` itself
      lines <- strwrap(s, width = w + 1)
      if (length(lines) <= max_lines) break
      w <- w + 1
    }
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

kegg_multi_cols <- c("pathway", "pathway_class", "pathway_category")

# The separator to split `feature` values by, or NULL for none.
feature_split <- function(feature, split) {
  if (is.null(split)) {
    return(if (feature %in% kegg_multi_cols) "; " else NULL)
  }
  if (isFALSE(split)) return(NULL)
  check_string(split, "split")
  split
}

# One row per value of a multi-valued `feature`; missing values become
# "Unassigned".
split_features <- function(long, split) {
  if (!is.null(split)) {
    parts <- strsplit(long$feature, split, fixed = TRUE)
    n <- lengths(parts)
    n[is.na(long$feature)] <- 1L
    parts[is.na(long$feature)] <- list(NA_character_)
    long <- long[rep(seq_len(nrow(long)), n), ]
    long$feature <- trimws(unlist(parts, use.names = FALSE))
    long$label <- NA_character_
  }
  long$feature[is.na(long$feature) | !nzchar(long$feature)] <- "Unassigned"
  long
}

# Stop if a sample has profiles from more than one k/scaled setting.
check_one_profile <- function(data, sample) {
  if (!all(c("k", "scaled") %in% names(data))) return(invisible())
  s <- unique(data.frame(sample = as.character(data[[sample]]),
                         k = data$k, scaled = data$scaled))
  multi <- unique(s$sample[duplicated(s$sample)])
  if (length(multi) > 0) {
    stop(length(multi), " sample(s) have profiles at more than one `k` or ",
         "`scaled` (e.g. ", multi[1], "); keep one setting first, e.g. ",
         "funprofiler_aggregate(..., k = 11, scaled = 1000).", call. = FALSE)
  }
  invisible()
}

abundance_label <- function(abundance) {
  switch(abundance,
    relative_abundance = "Relative abundance",
    abundance = "Abundance",
    pretty_name(abundance)
  )
}

# Axis or legend title with unit.
abundance_title <- function(abundance) {
  switch(abundance,
    relative_abundance = "Relative abundance (%)",
    abundance = "Abundance (proportion)",
    pretty_name(abundance)
  )
}
