#' Download and read the KEGG Orthology hierarchy
#'
#' funprofiler reports KEGG Orthology (KO) identifiers only (e.g. `K00845`).
#' `funprofiler_kegg()` reads the KEGG BRITE hierarchy `ko00001` ("KEGG
#' Orthology (KO)"), which gives each KO its gene symbol, name and EC numbers,
#' and places it in KEGG pathways and their classes. Give the result (or the
#' file) to [funprofiler_aggregate()] as `kegg`.
#'
#' The hierarchy has four levels, and a KO can sit in many places in it:
#' \describe{
#'   \item{A, `category`}{e.g. "Metabolism", "Environmental Information
#'     Processing", "Human Diseases", plus "Brite Hierarchies" and "Not
#'     Included in Pathway or Brite".}
#'   \item{B, `class`}{e.g. "Carbohydrate metabolism", "Membrane transport",
#'     "Drug resistance: antimicrobial".}
#'   \item{C, `pathway`}{a KEGG pathway map, e.g. "Glycolysis /
#'     Gluconeogenesis" (`pathway_id` `"ko00010"`), or, under "Brite
#'     Hierarchies", a BRITE table such as "Transporters" (`"ko02000"`).
#'     `type` says which: `"pathway"`, `"brite"` or `"other"`.}
#'   \item{D}{the KO itself.}
#' }
#'
#' **Download.** If `file` does not exist, the hierarchy is downloaded from
#' the KEGG REST API (<https://rest.kegg.jp/get/br:ko00001>, about 4 MB) and
#' saved there, so later calls read the saved copy. Save it once per project
#' (e.g. `"data/kegg/ko00001.keg"`) to keep the annotation fixed for the
#' whole analysis; the KEGG release date is printed and kept in the
#' `"kegg_updated"` attribute of the result, for your methods section. The
#' KEGG REST API is free for academic use; see
#' <https://www.kegg.jp/kegg/legal.html> for other uses. KEGG data may not be
#' redistributed, which is why funprofiler2lab does not include it.
#'
#' @param file Path of the saved hierarchy (KEGG "htext" format, `.keg`).
#'   Read if it exists; otherwise the hierarchy is downloaded to it (creating
#'   its directory). `NULL` downloads to a temporary file, used once.
#' @param url Where to download the hierarchy from.
#'
#' @return A tibble with one row per KO and place in the hierarchy, with
#'   columns `ko`, `ko_symbol`, `ko_name`, `ec`, `category`, `class`,
#'   `pathway`, `pathway_id` and `type`. Filter it (e.g. to drop the
#'   "Organismal Systems" and "Human Diseases" categories) before passing it
#'   to [funprofiler_aggregate()] to limit the pathways recorded.
#' @seealso [funprofiler_aggregate()], which joins it to the profiles.
#' @export
#' @examples
#' \dontrun{
#' kegg <- funprofiler_kegg("data/kegg/ko00001.keg")
#' kegg
#'
#' # the KOs of one pathway
#' kegg[kegg$pathway_id == "ko01501", c("ko", "ko_symbol", "ko_name")]
#'
#' # record only pathways of microbial relevance
#' kegg_microbial <- kegg[!kegg$category %in% c("Organismal Systems",
#'                                              "Human Diseases") |
#'                          kegg$class == "Drug resistance: antimicrobial", ]
#' }
funprofiler_kegg <- function(file = NULL,
                             url = "https://rest.kegg.jp/get/br:ko00001") {
  check_string(file, "file", null_ok = TRUE)
  check_string(url, "url")
  if (is.null(file)) {
    file <- tempfile(fileext = ".keg")
    on.exit(unlink(file), add = TRUE)
  }
  if (!file.exists(file)) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    message("Downloading the KEGG Orthology hierarchy from ", url, " ...")
    tmp <- paste0(file, ".part")
    on.exit(unlink(tmp), add = TRUE)
    ok <- tryCatch(
      utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
      error = function(e) FALSE, warning = function(w) FALSE
    )
    if (!ok || !file.exists(tmp) || file.size(tmp) == 0) {
      stop("Could not download the KEGG hierarchy from ", url, ".",
           call. = FALSE)
    }
    file.rename(tmp, file)
  }
  kegg <- read_kegg_htext(file)
  updated <- attr(kegg, "kegg_updated")
  if (!is.na(updated)) message("KEGG hierarchy last updated: ", updated, ".")
  kegg
}

# Internal helpers ---------------------------------------------------------

# Parse a KEGG BRITE htext file (lines starting A, B, C, D for the levels).
read_kegg_htext <- function(file) {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  level <- substr(lines, 1, 1)
  if (!any(level == "D")) {
    stop(file, " is not a KEGG BRITE hierarchy (htext) file.", call. = FALSE)
  }
  updated <- sub("^#\\s*Last updated:\\s*", "",
                 grep("^#\\s*Last updated:", lines, value = TRUE)[1])

  keep <- level %in% c("A", "B", "C", "D")
  lines <- lines[keep]
  level <- level[keep]
  text <- trimws(substring(lines, 2))
  # "09101 Carbohydrate metabolism" -> id and name
  id <- sub("^(\\S+).*$", "\\1", text)
  name <- trimws(sub("^\\S+\\s*", "", text))

  # carry each level's latest value down to the KO (D) lines; a new A
  # starts a new B and C, and a new B a new C
  pos <- seq_along(level)
  last <- function(lvl) cummax(ifelse(level == lvl, pos, 0L))
  last_a <- last("A")
  last_b <- last("B")
  last_c <- last("C")
  a <- c(NA_character_, name)[last_a + 1]
  b <- c(NA_character_, name)[last_b + 1]
  b[last_b < last_a] <- NA
  c_text <- c(NA_character_, name)[last_c + 1]
  c_id <- c(NA_character_, id)[last_c + 1]
  stale_c <- last_c < pmax(last_a, last_b)
  c_text[stale_c] <- NA
  c_id[stale_c] <- NA

  d <- level == "D"
  ko <- id[d]
  desc <- name[d]
  # "pfkA, PFK; 6-phosphofructokinase 1 [EC:2.7.1.11]"
  has_symbol <- grepl(";", desc, fixed = TRUE)
  symbol <- ifelse(has_symbol, sub(";.*$", "", desc), NA_character_)
  rest <- ifelse(has_symbol, trimws(sub("^[^;]*;", "", desc)), desc)
  ec <- regmatches_first(rest, "(?<=\\[EC:)[^]]+(?=\\])", perl = TRUE)
  ko_name <- trimws(sub("\\s*\\[EC:[^]]*\\]$", "", rest))

  c_name <- c_text[d]
  pathway_ref <- regmatches_first(c_name, "(?<=\\[(PATH|BR):)[^]]+(?=\\])",
                                  perl = TRUE)
  type <- ifelse(grepl("\\[PATH:", c_name), "pathway",
                 ifelse(grepl("\\[BR:", c_name), "brite", "other"))
  type[is.na(c_name)] <- "other"
  pathway <- trimws(sub("\\s*\\[(PATH|BR):[^]]*\\]$", "", c_name))

  out <- tibble::tibble(
    ko = ko,
    ko_symbol = symbol,
    ko_name = ko_name,
    ec = ec,
    category = a[d],
    class = b[d],
    pathway = pathway,
    pathway_id = ifelse(is.na(pathway_ref), c_id[d], pathway_ref),
    type = type
  )
  out <- out[grepl("^K[0-9]+$", out$ko), ]
  out <- dplyr::distinct(out)
  attr(out, "kegg_updated") <- if (length(updated)) updated else NA_character_
  out
}

# One row per KO: symbol, name and EC, with the pathways (type "pathway"
# only), their classes and categories as "; "-separated text.
kegg_per_ko <- function(kegg) {
  if (is.character(kegg) && length(kegg) == 1) {
    if (!file.exists(kegg)) {
      stop("KEGG file not found: ", kegg, call. = FALSE)
    }
    kegg <- read_kegg_htext(kegg)
  }
  check_data(kegg, "kegg")
  check_cols(kegg, c("ko", "ko_symbol", "ko_name"), "kegg")
  kegg <- tibble::as_tibble(kegg)
  for (col in setdiff(c("ec", "category", "class", "pathway", "type"),
                      names(kegg))) {
    kegg[[col]] <- NA_character_
  }
  kegg$ko <- sub("^ko:", "", as.character(kegg$ko))
  join_unique <- function(x) {
    x <- unique(x[!is.na(x) & nzchar(x)])
    if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
  }
  is_path <- !is.na(kegg$type) & kegg$type == "pathway"
  names_tab <- dplyr::summarise(
    kegg,
    ko_symbol = dplyr::first(stats::na.omit(.data$ko_symbol)),
    ko_name = dplyr::first(stats::na.omit(.data$ko_name)),
    ec = dplyr::first(stats::na.omit(.data$ec)),
    .by = "ko"
  )
  path_tab <- dplyr::summarise(
    kegg[is_path, ],
    pathway = join_unique(.data$pathway),
    pathway_class = join_unique(.data$class),
    pathway_category = join_unique(.data$category),
    .by = "ko"
  )
  out <- dplyr::left_join(names_tab, path_tab, by = "ko")
  for (col in c("ko_symbol", "ko_name", "ec")) {
    out[[col]] <- as.character(out[[col]])
  }
  out
}
