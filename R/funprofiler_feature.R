#' Abundance of one KO or pathway in each sample
#'
#' Sums the abundance of the KOs matching `feature` in each sample,
#' optionally as a centred log-ratio (CLR). Samples where no matching KO was
#' detected get an abundance of 0. This is the table behind
#' [funprofiler_feature_plot()], and is useful for modelling on its own.
#'
#' KOs match when `feature` is found in their `level` column, a regular
#' expression match ignoring case unless `fixed = TRUE`. With `level = "ko"`
#' (the default), `feature = "K01990"` picks one KO, and
#' `"K01990|K01992"` two. After [funprofiler_aggregate()] with `kegg`:
#' \itemize{
#'   \item `level = "pathway"`, `feature = "beta-Lactam resistance"` sums the
#'     KOs of a pathway (`pathway` lists all of a KO's pathways, so a KO
#'     matches if any of them does);
#'   \item `level = "pathway_class"`, `feature = "Drug resistance:
#'     antimicrobial"` sums a class of pathways;
#'   \item `level = "ko_name"` or `"ko_symbol"` match gene names, e.g.
#'     `"^bla"` with `level = "ko_symbol"`.
#' }
#' Each KO is counted once, however many of its pathways match. In regular
#' expressions, escape special characters (`"Glycolysis / Gluconeogenesis"`
#' is fine, but parentheses need `\\(`), or use `fixed = TRUE`.
#'
#' **CLR.** With `clr = TRUE`, each sample's composition is built from the
#' matching KOs, added together into one part, and every other KO (by
#' default; see `clr_level`) as a part of its own; KOs not detected in a
#' sample are 0 there. Zeros are replaced with `pseudocount`, and the CLR of
#' the feature is
#' \deqn{\log(x_{feature}) - \frac{1}{D}\sum_{j=1}^{D} \log(x_j)}
#' over the sample's \eqn{D} parts. Because funprofiler reports only KOs
#' detected in a sample, \eqn{D} is the number of KOs detected anywhere in
#' `data`, and the CLR depends on which samples are included and on the
#' pseudocount; report both.
#'
#' @inheritParams funprofiler_heatmap
#' @param feature Text (a regular expression unless `fixed = TRUE`) to look
#'   for in `level`, e.g. `"K01990"` or `"beta-Lactam resistance"`.
#' @param level Column to search for `feature`. Defaults to `"ko"`. Any
#'   column works, e.g. `"pathway"`, `"pathway_class"`, `"ko_name"` or
#'   `"ko_symbol"`.
#' @param fixed If `TRUE`, match `feature` exactly as written (case-sensitive,
#'   not a regular expression).
#' @param clr If `TRUE`, also return the CLR-transformed abundance; see
#'   Details.
#' @param clr_level Column defining the other parts of the composition for
#'   the CLR, with one value per KO. Defaults to `"ko"` (each KO).
#' @param pseudocount Value that replaces zeros before the CLR. Defaults to
#'   half the smallest non-zero abundance in `data`.
#' @param keep Other columns to carry into the result, e.g. subject, group or
#'   date. They must have one value per sample.
#'
#' @return A tibble with one row per sample: the `sample` column, the `keep`
#'   columns, `abundance` (the summed abundance, in the units of the
#'   `abundance` column), `n_kos` (the number of matching KOs detected), and
#'   with `clr = TRUE`, `clr`.
#' @seealso [funprofiler_feature_plot()] to plot it.
#' @export
#' @examples
#' profiles <- funprofiler_aggregate(funprofiler_example("profiles"),
#'                                   metadata = funprofiler_example("runs"))
#'
#' # K01990, ABC-2 type transport system ATP-binding protein
#' funprofiler_feature_abundance(profiles, "K01990",
#'                               keep = c("host_subject_id",
#'                                        "isolation_source"),
#'                               clr = TRUE)
#'
#' \dontrun{
#' profiles <- funprofiler_aggregate(
#'   funprofiler_example("profiles"), metadata = funprofiler_example("runs"),
#'   kegg = funprofiler_kegg("data/kegg/ko00001.keg")
#' )
#' funprofiler_feature_abundance(profiles, "beta-Lactam resistance",
#'                               level = "pathway", clr = TRUE)
#' }
funprofiler_feature_abundance <- function(data, feature, level = "ko",
                                          abundance = "relative_abundance",
                                          sample = "sample_id", fixed = FALSE,
                                          clr = FALSE, clr_level = "ko",
                                          pseudocount = NULL, keep = NULL) {
  check_data(data)
  for (arg in c("feature", "level", "abundance", "sample")) {
    check_string(get(arg), arg)
  }
  check_flag(fixed, "fixed")
  check_flag(clr, "clr")
  if (clr) check_string(clr_level, "clr_level")
  if (!is.null(keep) && !is.character(keep)) {
    stop("`keep` must be a character vector of column names.", call. = FALSE)
  }
  keep <- setdiff(keep, sample)
  check_cols(data, list(level, abundance, sample, if (clr) clr_level, keep))
  check_one_profile(data, sample)

  d <- tibble::tibble(
    sample = as.character(data[[sample]]),
    abundance = as.numeric(data[[abundance]]),
    match = grepl(feature, data[[level]], fixed = fixed,
                  ignore.case = !fixed),
    part = if (clr) as.character(data[[clr_level]]) else NA_character_
  )
  d$match[is.na(data[[level]])] <- FALSE
  if (!any(d$match)) {
    warning("`feature` \"", feature, "\" matched no KOs in `", level, "`.",
            call. = FALSE)
  }

  samples <- unique(d$sample[!is.na(d$sample)])
  out <- tibble::tibble(sample = samples)
  if (length(keep) > 0) {
    info <- dplyr::distinct(dplyr::bind_cols(
      tibble::tibble(sample = d$sample),
      tibble::as_tibble(data[keep])
    ))
    if (anyDuplicated(info$sample)) {
      stop("Each `keep` column must have one value per sample.",
           call. = FALSE)
    }
    out <- dplyr::left_join(out, info, by = "sample")
  }
  hits <- dplyr::summarise(
    d[d$match, ],
    abundance = sum(.data$abundance, na.rm = TRUE),
    n_kos = dplyr::n(),
    .by = "sample"
  )
  out <- dplyr::left_join(out, hits, by = "sample")
  out$abundance[is.na(out$abundance)] <- 0
  out$n_kos[is.na(out$n_kos)] <- 0L

  if (clr) {
    if (is.null(pseudocount)) pseudocount <- default_pseudocount(d$abundance)
    target <- "..feature.."
    d$part[d$match] <- target
    d$part[is.na(d$part)] <- "..unassigned.."
    d <- d[!is.na(d$sample), ]
    m <- long_to_matrix(d, "sample", "part", "abundance")
    if (!target %in% colnames(m)) {
      m <- cbind(m, 0)
      colnames(m)[ncol(m)] <- target
    }
    clr_m <- clr_rows(m, pseudocount)
    out$clr <- unname(clr_m[out$sample, target])
  }
  names(out)[1] <- sample
  out
}

#' Plot the abundance of one KO or pathway
#'
#' Focused plots of the abundance of a single function (a KO, or all KOs of a
#' KEGG pathway or class) across samples, as relative abundance (%) or
#' CLR-transformed (see [funprofiler_feature_abundance()] for how it is
#' computed).
#'
#' What is drawn depends on whether repeated samples are linked by `subject`:
#' \describe{
#'   \item{Without `subject`}{a box plot of the samples' abundance in each
#'     `group` (or all together), with the samples as points.}
#'   \item{With `subject`, `type = "trajectory"`}{each subject's samples
#'     joined by a line, in order. The x axis is `time` (a date or number,
#'     e.g. days since first sample) when given, otherwise the sample's
#'     position in the subject's series ("Sample 1", "Sample 2", ...),
#'     ordered by `time` or else by `sample`. With `group`, one panel per
#'     group.}
#'   \item{With `subject`, `type = "change"`}{the change in abundance from
#'     each subject's first to last sample, per `group`. Subjects with a
#'     single sample are left out.}
#'   \item{With `subject`, `type = "both"`}{the trajectory and change plots
#'     side by side (combined with patchwork).}
#' }
#'
#' @inheritParams funprofiler_feature_abundance
#' @param subject Optional column identifying the subject, to link a
#'   subject's repeated samples.
#' @param group Optional column of subject or sample groups (e.g. cases and
#'   controls, or sampling sites), for colours and panels.
#' @param time Optional column giving each sample's time (a `Date`, date
#'   text, or number), used to order and place a subject's samples.
#' @param type With `subject`: `"trajectory"`, `"change"` or `"both"`. Ignored
#'   without `subject`.
#' @param label Name of the feature for the axis title. Defaults to
#'   `feature`.
#' @param italic If `TRUE`, `label` is set in italics (e.g. for a gene
#'   symbol). Defaults to `FALSE`.
#' @param palette A viridis palette option for the group colours.
#'
#' @return A ggplot object (for `type = "both"`, a patchwork object). The
#'   per-sample values are in the `data` element of the (first) plot.
#' @seealso [funprofiler_feature_abundance()] for the values, and
#'   [funprofiler_heatmap()] for many features at once.
#' @export
#' @examples
#' profiles <- funprofiler_aggregate(funprofiler_example("profiles"),
#'                                   metadata = funprofiler_example("runs"))
#'
#' # one KO by swab type
#' funprofiler_feature_plot(profiles, "K01990", group = "isolation_source",
#'                          label = "K01990 (ABC-2 transporter ATPase)")
#'
#' # CLR-transformed
#' funprofiler_feature_plot(profiles, "K01990", group = "isolation_source",
#'                          clr = TRUE)
#'
#' # repeated samples per subject, over time
#' funprofiler_feature_plot(profiles, "K01990",
#'                          subject = "host_subject_id",
#'                          time = "collection_date", type = "both")
#'
#' \dontrun{
#' # a KEGG pathway, with annotation from funprofiler_kegg()
#' profiles <- funprofiler_aggregate(
#'   funprofiler_example("profiles"), metadata = funprofiler_example("runs"),
#'   kegg = funprofiler_kegg("data/kegg/ko00001.keg")
#' )
#' funprofiler_feature_plot(profiles, "beta-Lactam resistance",
#'                          level = "pathway", subject = "host_subject_id",
#'                          time = "collection_date", clr = TRUE,
#'                          type = "both")
#' }
funprofiler_feature_plot <- function(data, feature, level = "ko",
                                     abundance = "relative_abundance",
                                     sample = "sample_id", subject = NULL,
                                     group = NULL, time = NULL,
                                     type = c("trajectory", "change", "both"),
                                     clr = FALSE, clr_level = "ko",
                                     pseudocount = NULL, fixed = FALSE,
                                     label = feature, italic = FALSE,
                                     palette = "turbo") {
  check_string(subject, "subject", null_ok = TRUE)
  check_string(group, "group", null_ok = TRUE)
  check_string(time, "time", null_ok = TRUE)
  check_string(label, "label")
  check_flag(italic, "italic")
  type <- match.arg(type)

  vals <- funprofiler_feature_abundance(
    data, feature = feature, level = level, abundance = abundance,
    sample = sample, fixed = fixed, clr = clr, clr_level = clr_level,
    pseudocount = pseudocount, keep = unique(c(subject, group, time))
  )
  vals$.sample <- vals[[sample]]
  vals$.y <- if (clr) vals$clr else vals$abundance
  vals$.group <- if (is.null(group)) "All samples" else
    as.character(vals[[group]])

  name <- md_escape(label)
  if (italic) name <- md_italic(name)
  y_lab <- if (clr) {
    paste0(name, " abundance<br>(CLR-transformed)")
  } else {
    paste0(name, "<br>", tolower(abundance_title(abundance)))
  }
  colour_scale <- ggplot2::scale_colour_viridis_d(option = palette,
                                                  begin = 0.1, end = 0.9)

  if (is.null(subject)) {
    p <- ggplot2::ggplot(vals, ggplot2::aes(x = .data$.group, y = .data$.y,
                                            colour = .data$.group)) +
      ggplot2::geom_boxplot(outlier.shape = NA, width = 0.5) +
      ggplot2::geom_point(position = ggplot2::position_jitter(
        width = 0.15, height = 0, seed = 16
      )) +
      colour_scale +
      ggplot2::labs(x = NULL, y = y_lab)
    return(feature_theme(p))
  }

  vals$.subject <- as.character(vals[[subject]])
  vals <- vals[!is.na(vals$.subject), ]
  if (!is.null(time)) {
    vals$.time <- vals[[time]]
    if (!is.numeric(vals$.time)) vals$.time <- as_date(vals$.time)
  } else {
    vals$.time <- NA
  }
  vals <- dplyr::arrange(vals, .data$.subject, .data$.time, .data$.sample)
  vals <- dplyr::mutate(vals, .order = dplyr::row_number(),
                        .n = dplyr::n(), .by = ".subject")
  groups_per_subject <- dplyr::summarise(
    vals, n = dplyr::n_distinct(.data$.group), .by = ".subject"
  )
  if (any(groups_per_subject$n > 1) && type != "trajectory") {
    warning("Some subjects have samples in more than one `group`; the ",
            "change plot uses each subject's first sample's group.",
            call. = FALSE)
  }

  # trajectory
  use_time <- !is.null(time) && !all(is.na(vals$.time))
  traj_data <- vals
  traj_data$.x <- if (use_time) traj_data$.time else
    factor(paste("Sample", traj_data$.order),
           levels = paste("Sample", seq_len(max(traj_data$.order))))
  p_traj <- ggplot2::ggplot(
    traj_data,
    ggplot2::aes(x = .data$.x, y = .data$.y, colour = .data$.group)
  ) +
    ggplot2::geom_line(ggplot2::aes(group = .data$.subject), alpha = 0.3) +
    ggplot2::geom_point() +
    colour_scale +
    ggplot2::labs(x = if (use_time) pretty_name(time) else NULL, y = y_lab)
  if (!is.null(group)) {
    p_traj <- p_traj + ggplot2::facet_wrap(ggplot2::vars(.data$.group))
  }
  p_traj <- feature_theme(p_traj)
  if (type == "trajectory") return(p_traj)

  # change, first to last sample
  change <- dplyr::summarise(
    vals[vals$.n > 1, ],
    .group = dplyr::first(.data$.group),
    .change = dplyr::last(.data$.y) - dplyr::first(.data$.y),
    .by = ".subject"
  )
  n_single <- length(unique(vals$.subject[vals$.n == 1]))
  if (n_single > 0) {
    message(n_single, " subject(s) with a single sample were left out of ",
            "the change plot.")
  }
  if (nrow(change) == 0) {
    stop("No subject has more than one sample, so there is no change to ",
         "plot. Use `type = \"trajectory\"`.", call. = FALSE)
  }
  change_lab <- if (clr) {
    paste0("Change in ", name, "<br>abundance (CLR)")
  } else if (abundance == "relative_abundance") {
    paste0("Change in ", name, "<br>relative abundance (percentage points)")
  } else {
    paste0("Change in ", name, "<br>", tolower(abundance_title(abundance)))
  }
  p_change <- ggplot2::ggplot(
    change, ggplot2::aes(x = .data$.group, y = .data$.change,
                         colour = .data$.group)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50") +
    change_points() +
    colour_scale +
    ggplot2::labs(x = NULL, y = change_lab)
  p_change <- feature_theme(p_change)
  if (type == "change") return(p_change)

  patchwork::wrap_plots(p_traj, p_change, widths = c(2, 1))
}

change_points <- function() {
  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    ggbeeswarm::geom_beeswarm(shape = 21, size = 2)
  } else {
    ggplot2::geom_point(
      shape = 21, size = 2,
      position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 16)
    )
  }
}

feature_theme <- function(p) {
  p +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "none",
      axis.title.y = ggtext::element_markdown(colour = "black"),
      axis.title.x = ggtext::element_markdown(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_rect(fill = "white")
    )
}
