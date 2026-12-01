#' Combine funprofiler KO profiles and join sample metadata and KEGG annotation
#'
#' Reads funprofiler profiles (one `<id>_k<k>_scale<scaled>_ko_profiles.csv`
#' file per sample, as written by `sra2lab::funprofiler_runs()`,
#' `funprofiler_stream()` and `funprofiler_local()`), combines them into one
#' tibble with a row per sample and KEGG Orthology (KO) group, and joins
#' sample metadata and, optionally, KEGG names and pathways.
#'
#' The steps are:
#' \enumerate{
#'   \item **Read.** Every profile (columns `ko_id` and `abundance`) is read
#'     and the tables are stacked. Profiles with no KOs (header only)
#'     contribute no rows, and are listed in a message.
#'   \item **Sample IDs and parameters.** `sample_id`, `k` (the protein k-mer
#'     size) and `scaled` are taken from each file name:
#'     `SRR41520873_k11_scale1000_ko_profiles.csv` gives `SRR41520873`, 11
#'     and 1000. For files named otherwise, `sample_id` is the file name
#'     without `_ko_profiles`, `.csv` or `.csv.gz`, and `k` and `scaled` are
#'     `NA`. Give `sample_pattern`, a regular expression, to extract the ID
#'     from the file path instead.
#'   \item **Abundances.** `ko` is the KO identifier without funprofiler's
#'     `ko:` prefix (`ko:K00845` becomes `K00845`). funprofiler's `abundance`
#'     is each KO's share of the KO content found in the sample (the
#'     abundances of a sample sum to 1); `relative_abundance` is the same in
#'     percent, the scale the plotting functions use by default.
#'   \item **Profile settings.** A sample profiled at several `k` or `scaled`
#'     values has a profile for each, and those rows are kept, each with its
#'     own `k` and `scaled`. Choose one setting with the `k` and `scaled`
#'     arguments before plotting: the plotting functions stop if a sample has
#'     more than one profile.
#'   \item **KEGG annotation.** With `kegg` (from [funprofiler_kegg()]),
#'     `ko_symbol` (e.g. `glk`), `ko_name` (e.g. `glucokinase`) and `ec` are
#'     joined by `ko`, with `pathway`, `pathway_class` and
#'     `pathway_category`: the KEGG pathway maps the KO belongs to, their
#'     classes (e.g. "Carbohydrate metabolism") and top-level categories
#'     (e.g. "Metabolism"). A KO is often in several pathways, so these hold
#'     all of them, separated by `"; "`; [funprofiler_heatmap()] and
#'     [funprofiler_feature_abundance()] split them. KOs in no pathway (BRITE
#'     tables only, or unclassified) get `NA`. `ko_label` (e.g.
#'     `"K00845 glk"`) labels KOs in plots. KOs missing from `kegg` (for
#'     example KOs since retired by KEGG) are counted in a message.
#'   \item **Metadata.** With `metadata`, sample metadata is left-joined by
#'     `sample_id` = `metadata[[metadata_id]]`, so every KO carries its
#'     sample's subject, collection date, site, and so on. Samples without a
#'     metadata row are kept (with `NA`s) and reported with a warning.
#' }
#'
#' @param profiles The funprofiler profiles: a directory (all files in it
#'   matching `pattern` are read), a character vector of profile files, or a
#'   data frame already read from them, with columns `ko_id` and `abundance`
#'   and the sample in `sample_id` (or `run_accession`), and optionally `k`
#'   and `scaled`.
#' @param metadata Optional sample metadata: a data frame, or the path to a
#'   CSV or TSV file, with one row per sample. The run table from
#'   `sra2lab::get_bioproject_runs()` works directly.
#' @param metadata_id Column of `metadata` holding the sample IDs that match
#'   `sample_id`. Defaults to `"run_accession"`, as in an sra2lab run table;
#'   for `sra2lab::funprofiler_local()` profiles, use the specimen ID column.
#' @param kegg Optional KEGG annotation: the tibble from [funprofiler_kegg()]
#'   (possibly filtered), or the path to a KEGG `ko00001` htext file saved by
#'   it.
#' @param k,scaled Optional protein k-mer size(s) and scaled value(s) to
#'   keep, for profiles made at several settings. `NULL` (the default) keeps
#'   all.
#' @param sample_pattern Optional regular expression (Perl-compatible) that
#'   extracts the sample ID from each profile's file path. Files where it
#'   does not match get `sample_id` `NA`, with a warning.
#' @param pattern Regular expression for the profile files when `profiles` is
#'   a directory. Defaults to files ending in `_ko_profiles.csv` (or
#'   `.csv.gz`).
#'
#' @return A tibble with one row per sample and KO, holding `sample_id`,
#'   `ko`, `k`, `scaled`, `abundance` (proportion), `relative_abundance` (%),
#'   funprofiler's `ko_id`, the KEGG columns when `kegg` is given (otherwise
#'   just `ko_label`, equal to `ko`), and the `metadata` columns.
#' @seealso [funprofiler_kegg()] for the annotation, and
#'   [funprofiler_timeline()], [funprofiler_heatmap()] and
#'   [funprofiler_feature_plot()], which plot the result.
#' @export
#' @examples
#' profiles <- funprofiler_aggregate(funprofiler_example("profiles"),
#'                                   metadata = funprofiler_example("runs"))
#' profiles
#'
#' # KOs detected per sample
#' table(profiles$sample_id)
#'
#' \dontrun{
#' # with KEGG names and pathways (downloaded once, then read from the file)
#' profiles <- funprofiler_aggregate(
#'   "data/funprofiler",
#'   metadata = "data/PRJNA1556220_runs.csv",
#'   kegg = funprofiler_kegg("data/kegg/ko00001.keg")
#' )
#'
#' # profiles made at two k-mer sizes: keep k = 11
#' profiles <- funprofiler_aggregate("data/funprofiler", k = 11)
#'
#' # local reads, with sample metadata keyed by specimen ID
#' profiles <- funprofiler_aggregate(
#'   "data/funprofiler",
#'   metadata = "tabs/specimens.csv", metadata_id = "specimen_id"
#' )
#' }
funprofiler_aggregate <- function(profiles, metadata = NULL,
                                  metadata_id = "run_accession", kegg = NULL,
                                  k = NULL, scaled = NULL,
                                  sample_pattern = NULL,
                                  pattern = "_ko_profiles\\.csv(\\.gz)?$") {
  check_string(metadata_id, "metadata_id")
  check_string(sample_pattern, "sample_pattern", null_ok = TRUE)
  for (arg in c("k", "scaled")) {
    x <- get(arg)
    if (!is.null(x) && (!is.numeric(x) || anyNA(x) || length(x) == 0)) {
      stop("`", arg, "` must be NULL or numbers.", call. = FALSE)
    }
  }

  out <- read_ko_profiles(profiles, pattern, sample_pattern)
  if (!is.null(k) || !is.null(scaled)) {
    keep <- (is.null(k) | out$k %in% k) & (is.null(scaled) | out$scaled %in% scaled)
    if (!any(keep)) {
      stop("No profiles with the requested `k` and `scaled`; the profiles ",
           "have ", describe_settings(out), ".", call. = FALSE)
    }
    out <- out[keep, ]
  }
  settings <- unique(out[c("k", "scaled")])
  if (nrow(settings) > 1) {
    message("The profiles were made at more than one setting (",
            describe_settings(out), "). Choose one with `k` and `scaled` ",
            "before plotting.")
  }
  if (anyDuplicated(out[c("sample_id", "k", "scaled", "ko")])) {
    stop("Some samples list a KO more than once at the same `k` and ",
         "`scaled`. Are two profiles named with the same sample ID?",
         call. = FALSE)
  }

  out <- join_kegg(out, kegg)

  if (!is.null(metadata)) {
    out <- join_metadata(out, metadata, metadata_id)
  }

  first <- intersect(
    c("sample_id", "ko", "k", "scaled", "abundance", "relative_abundance",
      "ko_label", "ko_symbol", "ko_name", "ec", "pathway", "pathway_class",
      "pathway_category", "ko_id"),
    names(out)
  )
  out <- dplyr::relocate(out, dplyr::all_of(first))
  dplyr::arrange(out, .data$sample_id, .data$k, .data$scaled,
                 dplyr::desc(.data$abundance))
}

# Internal helpers ---------------------------------------------------------

read_ko_profiles <- function(profiles, pattern, sample_pattern = NULL) {
  if (is.data.frame(profiles)) {
    tab <- tibble::as_tibble(profiles)
    names(tab) <- snake_case(names(tab))
    if (!"sample_id" %in% names(tab) && "run_accession" %in% names(tab)) {
      tab$sample_id <- tab$run_accession
    }
    check_cols(tab, c("sample_id", "ko_id", "abundance"), "profiles")
    if (!is.null(sample_pattern)) {
      warning("`sample_pattern` is ignored when `profiles` is a data frame.",
              call. = FALSE)
    }
    for (col in setdiff(c("k", "scaled"), names(tab))) tab[[col]] <- NA_real_
    tab$sample_id <- as.character(tab$sample_id)
  } else {
    if (!is.character(profiles) || length(profiles) == 0 ||
        anyNA(profiles)) {
      stop("`profiles` must be a directory, profile file paths, or a data ",
           "frame.", call. = FALSE)
    }
    files <- if (length(profiles) == 1 && dir.exists(profiles)) {
      list.files(profiles, pattern = pattern, full.names = TRUE)
    } else {
      profiles
    }
    if (length(files) == 0) {
      stop("No funprofiler profiles matching `pattern` found in ", profiles,
           ".", call. = FALSE)
    }
    missing <- files[!file.exists(files)]
    if (length(missing) > 0) {
      stop("Profile file", if (length(missing) > 1) "s", " not found: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    info <- ko_file_info(files, sample_pattern)
    tabs <- lapply(seq_along(files), function(i) {
      t <- readr::read_csv(
        files[i], col_types = readr::cols(.default = readr::col_character()),
        show_col_types = FALSE, progress = FALSE
      )
      names(t) <- snake_case(names(t))
      check_cols(t, c("ko_id", "abundance"),
                 paste0("profiles` file `", basename(files[i])))
      if (nrow(t) == 0) return(NULL)
      t$sample_id <- info$sample_id[i]
      t$k <- info$k[i]
      t$scaled <- info$scaled[i]
      t$profile_file <- files[i]
      t
    })
    empty <- vapply(tabs, is.null, logical(1))
    if (any(empty)) {
      message(sum(empty), " profile(s) with no KOs contribute no rows: ",
              paste(utils::head(basename(files[empty]), 5), collapse = ", "),
              if (sum(empty) > 5) ", ...")
    }
    if (all(empty)) {
      stop("All profiles are empty.", call. = FALSE)
    }
    tab <- dplyr::bind_rows(tabs)
  }
  tab$abundance <- suppressWarnings(as.numeric(tab$abundance))
  tab$k <- suppressWarnings(as.numeric(tab$k))
  tab$scaled <- suppressWarnings(as.numeric(tab$scaled))
  tab$ko_id <- as.character(tab$ko_id)
  tab$ko <- sub("^ko:", "", tab$ko_id)
  tab$relative_abundance <- tab$abundance * 100
  tab
}

# Sample ID, k and scaled from profile file names such as
# "SRR123_k11_scale1000_ko_profiles.csv".
ko_file_info <- function(files, sample_pattern = NULL) {
  base <- basename(files)
  rx <- "^(.*)_k([0-9]+)_scale([0-9]+)_ko_profiles\\.csv(\\.gz)?$"
  std <- grepl(rx, base)
  id <- sub("(_ko_profiles)?\\.csv(\\.gz)?$", "", base)
  id[std] <- sub(rx, "\\1", base[std])
  k <- scaled <- rep(NA_real_, length(base))
  k[std] <- as.numeric(sub(rx, "\\2", base[std]))
  scaled[std] <- as.numeric(sub(rx, "\\3", base[std]))
  if (!is.null(sample_pattern)) {
    id <- regmatches_first(files, sample_pattern, perl = TRUE)
    if (anyNA(id)) {
      warning("`sample_pattern` did not match ", sum(is.na(id)),
              " profile file(s); their `sample_id` is NA.", call. = FALSE)
    }
  }
  tibble::tibble(sample_id = id, k = k, scaled = scaled)
}

describe_settings <- function(out) {
  s <- unique(out[c("k", "scaled")])
  paste0("k = ", s$k, ", scaled = ", s$scaled, collapse = "; ")
}

join_kegg <- function(out, kegg) {
  if (is.null(kegg)) {
    out$ko_label <- out$ko
    return(out)
  }
  ann <- kegg_per_ko(kegg)
  clash <- setdiff(intersect(names(ann), names(out)), "ko")
  if (length(clash) > 0) out <- out[setdiff(names(out), clash)]
  out <- dplyr::left_join(out, ann, by = "ko")
  matched <- out$ko %in% ann$ko
  n_unmatched <- length(unique(out$ko[!matched]))
  if (n_unmatched > 0) {
    message(n_unmatched, " KO(s) not found in `kegg`; they have no name or ",
            "pathway. KEGG retires and merges KOs, so a few are expected if ",
            "`kegg` is newer than the funprofiler database.")
  }
  out$ko_label <- ifelse(is.na(out$ko_symbol), out$ko,
                         paste(out$ko, out$ko_symbol))
  out
}

join_metadata <- function(out, metadata, metadata_id) {
  if (is.character(metadata) && length(metadata) == 1) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata, call. = FALSE)
    }
    metadata <- read_table(metadata)
  }
  check_data(metadata, "metadata")
  check_cols(metadata, metadata_id, "metadata")
  metadata <- tibble::as_tibble(metadata)
  metadata[[metadata_id]] <- as.character(metadata[[metadata_id]])
  if (anyDuplicated(metadata[[metadata_id]][!is.na(metadata[[metadata_id]])])) {
    stop("`metadata` has more than one row for some `", metadata_id,
         "` values; it must have one row per sample.", call. = FALSE)
  }
  # Keep the profile's columns when names clash, except for the join key.
  clash <- setdiff(intersect(names(metadata), names(out)), metadata_id)
  if (length(clash) > 0) {
    names(metadata)[match(clash, names(metadata))] <-
      paste0(clash, "_metadata")
  }
  if (metadata_id != "sample_id") {
    metadata <- dplyr::rename(metadata, sample_id = dplyr::all_of(metadata_id))
  }
  unmatched <- setdiff(unique(out$sample_id), metadata$sample_id)
  if (length(unmatched) > 0) {
    warning(length(unmatched), " sample(s) have no row in `metadata`: ",
            paste(utils::head(unmatched, 5), collapse = ", "),
            if (length(unmatched) > 5) ", ...", call. = FALSE)
  }
  dplyr::left_join(out, metadata, by = "sample_id")
}
