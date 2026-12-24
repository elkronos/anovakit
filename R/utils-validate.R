# Shared input validation and data preparation ------------------------------
#
# Every exported function routes through these helpers so that a bad argument
# produces the same error text wherever it is supplied, and so that missing
# values, factor coercion and cell construction are handled once.

#' Stop with a formatted message and no call context
#' @param fmt sprintf-style format string.
#' @param ... values interpolated into \code{fmt}.
#' @noRd
.stopf <- function(fmt, ...) {
  stop(sprintf(fmt, ...), call. = FALSE)
}

#' Backtick-quote a column name so it can be used in a formula
#'
#' \code{stats::reformulate()} does not quote non-syntactic names, so a column
#' called \code{"my group"} produces a parse error. Quoting first makes every
#' column name usable.
#'
#' @param x character vector of column names.
#' @return \code{x} with each element wrapped in backticks.
#' @noRd
.bq <- function(x) {
  if (length(x) == 0L) return(character(0))
  bad <- grepl("`", x, fixed = TRUE)
  if (any(bad)) {
    # A backtick inside a name cannot be escaped in an R formula. Stripping it
    # would silently retarget the term at a different column.
    .stopf("Column name(s) containing a backtick cannot be used in a model formula: %s. Rename the column.",
           paste(x[bad], collapse = ", "))
  }
  # Inside backticks R still reads a backslash as the start of an escape, so
  # the parsed name would differ from the column's, or not parse at all.
  bad <- grepl("\\", x, fixed = TRUE)
  if (any(bad)) {
    .stopf("Column name(s) containing a backslash cannot be used in a model formula: %s. Rename the column.",
           paste(x[bad], collapse = ", "))
  }
  paste0("`", x, "`")
}

#' Build a formula from column names, quoting them
#'
#' @param response single column name, or \code{NULL} for a one-sided formula.
#' @param terms character vector of term labels (already-composed terms such as
#'   \code{"a:b"} are passed through untouched when \code{quote_terms = FALSE}).
#' @param quote_terms should \code{terms} be backtick-quoted?
#' @param env environment attached to the formula.
#' @noRd
.formula <- function(response, terms, quote_terms = TRUE,
                     env = parent.frame()) {
  tl <- if (quote_terms) .bq(terms) else terms
  if (length(tl) == 0L) tl <- "1"
  stats::reformulate(tl,
                     response = if (is.null(response)) NULL else .bq(response),
                     env = env)
}

#' Coerce anything data.frame-like to a plain data.frame
#'
#' \code{data.table} and \code{tbl_df} objects change the meaning of
#' \code{x[, cols, drop = FALSE]}, which is how every function here subsets.
#' Converting once at the door removes a whole class of failure.
#'
#' @param data object to coerce.
#' @param arg argument name used in the error message.
#' @noRd
.as_df <- function(data, arg = "data") {
  if (missing(data) || is.null(data)) {
    .stopf("`%s` is required.", arg)
  }
  if (!is.data.frame(data)) {
    .stopf("`%s` must be a data.frame (or anything that inherits from one, such as a data.table or a tibble); got %s.",
           arg, paste(class(data), collapse = "/"))
  }
  if (!identical(class(data), "data.frame")) {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  if (nrow(data) == 0L) {
    .stopf("`%s` has no rows.", arg)
  }
  dup <- unique(names(data)[duplicated(names(data))])
  if (length(dup) > 0L) {
    .stopf("`%s` has duplicated column name(s): %s. Referring to one by name would silently pick the first.",
           arg, paste(dup, collapse = ", "))
  }
  data
}

#' Validate that an argument is a single non-empty character string
#' @noRd
.check_name <- function(x, arg) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    .stopf("`%s` must be a single column name given as a character string.", arg)
  }
  invisible(x)
}

#' Validate that an argument is a character vector of column names
#' @noRd
.check_names <- function(x, arg, min_length = 1L) {
  if (!is.character(x) || length(x) < min_length || anyNA(x) || !all(nzchar(x))) {
    .stopf("`%s` must be a character vector of at least %d column name(s).",
           arg, min_length)
  }
  if (anyDuplicated(x)) {
    .stopf("`%s` contains duplicated column names: %s.",
           arg, paste(unique(x[duplicated(x)]), collapse = ", "))
  }
  invisible(x)
}

#' Validate that named columns exist in the data
#' @noRd
.check_columns <- function(data, cols, arg) {
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0L) {
    .stopf("%s not found in `data`: %s. Available columns: %s.",
           arg, paste(missing_cols, collapse = ", "),
           paste(utils::head(names(data), 30L), collapse = ", "))
  }
  invisible(TRUE)
}

#' Validate a confidence level
#' @noRd
.check_conf_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    .stopf("`conf_level` must be a single number strictly between 0 and 1; got %s.",
           paste(format(conf_level), collapse = ", "))
  }
  invisible(conf_level)
}

#' Validate a length-one logical
#' @noRd
.check_flag <- function(x, arg) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    .stopf("`%s` must be TRUE or FALSE.", arg)
  }
  invisible(x)
}

#' Validate that a column is numeric
#' @noRd
.check_numeric_col <- function(data, col, role = "Response") {
  if (!is.numeric(data[[col]])) {
    .stopf("%s `%s` must be numeric; it is %s.",
           role, col, paste(class(data[[col]]), collapse = "/"))
  }
  invisible(TRUE)
}

#' Make the analysed numeric columns plain vectors
#'
#' Two kinds of column pass \code{is.numeric()} but are not what base R's
#' modelling code reads them as. A \code{bit64::integer64} column (what
#' \code{data.table::fread()} and database drivers return for large integers)
#' stores each value as the bit pattern of a 64-bit integer in a double, so
#' \code{complete.cases()}, \code{model.frame()} and \code{var()} read 1000 as
#' about 5e-321 and a negative value as NaN. It is converted with its own
#' \code{as.double()} method, which is exact below 2^53; a larger value could
#' be silently rounded, so it is refused. A matrix column (from
#' \code{I(cbind(...))}, \code{aggregate()} or \code{scale()}) has one value
#' per row only when it has one column: that one is dropped to a vector, and
#' a wider one is refused, since the analysis would otherwise index its
#' 2n values as if they were n rows.
#'
#' A \code{haven_labelled} column (an SPSS, Stata or SAS import) has methods
#' only while haven is loaded; without them, vctrs refuses arithmetic on it.
#' Its codes are used as they are, whether or not haven is loaded, and the
#' values an SPSS file declares missing become \code{NA}. A \code{POSIXlt}
#' column is a list of date parts, and is converted to \code{POSIXct}.
#' @param data a plain data.frame.
#' @param roles named list; each element is the column name(s) playing one
#'   role, and its name (\code{"Response"}, \code{"Covariate"}, ...) is how the
#'   column is described in an error. \code{NULL} elements and names that are
#'   not columns are skipped (they are reported elsewhere).
#' @return \code{data}, with those columns replaced.
#' @noRd
.as_plain_columns <- function(data, roles) {
  for (r in names(roles)) {
    for (col in roles[[r]]) {
      x <- data[[col]]
      if (is.null(x)) next
      if (is.data.frame(x) || length(dim(x)) == 2L) {
        if (NCOL(x) != 1L) {
          .stopf("%s `%s` is a %d-column %s; supply a single column.",
                 r, col, NCOL(x),
                 if (is.data.frame(x)) "data frame" else "matrix")
        }
        x <- if (is.data.frame(x)) x[[1L]] else
          if (is.object(x)) x[, 1L] else as.vector(x)
      }
      if (inherits(x, "haven_labelled")) x <- .unlabel(x)
      if (inherits(x, "POSIXlt")) x <- as.POSIXct(x)
      if (is.list(x)) {
        .stopf("%s `%s` is a list column; supply a column with one value per row.",
               r, col)
      }
      if (inherits(x, "integer64")) {
        if (!isNamespaceLoaded("bit64")) {
          .stopf("%s `%s` is of class integer64, but the bit64 package is not loaded, so its values cannot be read. Load bit64, or convert the column with as.numeric().",
                 r, col)
        }
        # bit64 warns when a value is rounded; that case is an error below.
        v <- suppressWarnings(as.double(x))
        if (any(abs(v) >= 2^53, na.rm = TRUE)) {
          .stopf("%s `%s` is of class integer64 and holds values of 2^53 or more, which cannot all be represented exactly as double-precision numbers. Rescale the column, or convert it yourself if the rounding is acceptable.",
                 r, col)
        }
        x <- v
      }
      data[[col]] <- x
    }
  }
  data
}

#' The plain codes of a haven_labelled vector
#' @noRd
.unlabel <- function(x) {
  na_values <- attr(x, "na_values", exact = TRUE)
  na_range <- attr(x, "na_range", exact = TRUE)
  attributes(x) <- NULL
  if (!is.null(na_values)) x[x %in% na_values] <- NA
  if (length(na_range) == 2L) {
    x[!is.na(x) & x >= na_range[1L] & x <= na_range[2L]] <- NA
  }
  x
}

#' Generate a column name that does not collide with existing ones
#'
#' @param data data.frame whose names must be avoided.
#' @param candidate preferred name.
#' @noRd
.safe_name <- function(data, candidate) {
  nm <- candidate
  i <- 0L
  while (nm %in% names(data)) {
    i <- i + 1L
    nm <- paste0(candidate, ".", i)
  }
  nm
}

#' Subset to the analysed columns, coerce grouping variables, drop incomplete rows
#'
#' @param data a plain data.frame.
#' @param cols character vector of every column the analysis touches.
#' @param factors character vector of columns to coerce to factor and droplevels.
#' @param keep_all keep every column of \code{data} (\code{TRUE}) or only
#'   \code{cols} (\code{FALSE}). Complete-case filtering always uses \code{cols}
#'   alone, so an unrelated column full of \code{NA} never removes a row.
#' @return list with \code{data}, \code{n_removed} and \code{notes}.
#' @noRd
.prepare_frame <- function(data, cols, factors = character(0), keep_all = TRUE,
                           keep_infinite = character(0),
                           quiet_factors = character(0)) {
  cols <- unique(cols)
  sub <- data[, cols, drop = FALSE]
  keep <- stats::complete.cases(sub)
  # Which columns held a value that removed its row, and of which kind, so the
  # note names only those columns and only the kinds that occurred.
  bad_cols <- cols[vapply(sub, anyNA, logical(1))]
  any_missing <- !all(keep)
  any_infinite <- FALSE

  # A factor can carry NA as an explicit level (factor(x, exclude = NULL), or
  # addNA()). complete.cases() sees a valid code and keeps the row, but every
  # model and test downstream treats the value as missing and drops it without
  # counting it. Treat it as missing here, where it is counted and reported.
  n_na_level <- 0L
  for (cn in cols) {
    v <- sub[[cn]]
    if (is.factor(v) && anyNA(levels(v))) {
      bad <- is.na(levels(v))[as.integer(v)] %in% TRUE
      n_na_level <- n_na_level + sum(bad & keep)
      if (any(bad)) {
        bad_cols <- c(bad_cols, cn)
        any_missing <- TRUE
      }
      keep <- keep & !bad
    }
  }

  # Inf and -Inf survive complete.cases() but cannot be modelled. Treat them as
  # missing rather than letting them reach a variance or a link function. A
  # rank-based analysis can use them, so a caller may exempt columns.
  for (cn in setdiff(cols, keep_infinite)) {
    v <- sub[[cn]]
    if (is.numeric(v)) {
      bad <- is.finite(v) == FALSE & !is.na(v)
      if (any(bad)) {
        bad_cols <- c(bad_cols, cn)
        any_infinite <- TRUE
      }
      keep <- keep & !bad
    }
  }
  n_removed <- sum(!keep)
  if (keep_all) {
    # Columns without a name cannot be carried into a model frame: lm() fails
    # on them with "attempt to use zero-length variable name".
    named <- !is.na(names(data)) & nzchar(names(data))
    out_cols <- which(named | names(data) %in% cols)
  } else {
    out_cols <- match(cols, names(data))
  }
  out <- data[keep, out_cols, drop = FALSE]
  row.names(out) <- NULL

  notes <- character(0)
  if (n_removed > 0L) {
    what <- c(if (any_missing) "missing", if (any_infinite) "infinite")
    notes <- c(notes, sprintf(
      "Dropped %d row(s) with %s values in: %s.",
      n_removed, paste(what, collapse = " or "),
      paste(intersect(cols, bad_cols), collapse = ", ")))
    if (n_na_level > 0L) {
      notes <- c(notes, sprintf(
        "%d of them had NA as an explicit factor level, which is treated as missing. Recode it to a named level to keep those rows.",
        n_na_level))
    }
  }
  if (nrow(out) == 0L) {
    .stopf("No complete cases remain after removing rows with %s values in: %s.",
           paste(what, collapse = " or "),
           paste(intersect(cols, bad_cols), collapse = ", "))
  }

  # A group whose every row was incomplete disappears from the analysis once
  # its level is dropped below, turning, say, a three-group comparison into a
  # two-group one. The row count above does not show that, so name the group.
  if (n_removed > 0L) notes <- c(notes, .lost_level_notes(sub, keep, factors))

  for (f in factors) {
    if (!is.factor(out[[f]])) {
      n_lev <- length(unique(out[[f]]))
      if (is.numeric(out[[f]]) && n_lev > 20L && !f %in% quiet_factors) {
        notes <- c(notes, sprintf(
          "Grouping variable `%s` is numeric with %d distinct values and was converted to a factor. If it is a covariate rather than a group, this is not the function you want.",
          f, n_lev))
      }
      out[[f]] <- .as_group_factor(out[[f]], f)
    }
    out[[f]] <- droplevels(out[[f]])
  }

  list(data = out, n_removed = n_removed, notes = notes)
}

#' Name the groups that lost every row
#'
#' A group whose every row is dropped disappears from the analysis once its
#' level is dropped, turning, say, a three-group comparison into a two-group
#' one. A row count does not show that, so the group is named.
#' @param data the rows before dropping.
#' @param keep logical, the rows kept.
#' @param factors grouping columns of \code{data}.
#' @param what what the lost groups had none of, for the note.
#' @return character vector of notes, one per grouping column that lost a level.
#' @noRd
.lost_level_notes <- function(data, keep, factors, what = "complete rows") {
  notes <- character(0)
  for (f in factors) {
    v <- data[[f]]
    key <- if (is.factor(v)) as.character(v) else v
    lost <- unique(key[!keep])
    lost <- lost[!is.na(lost) & !lost %in% key[keep]]
    if (is.factor(v)) lost <- intersect(levels(v), lost)
    if (length(lost) > 0L) {
      notes <- c(notes, sprintf(
        "%s %s of `%s` had no %s, so %s dropped from the analysis.",
        if (length(lost) == 1L) "Level" else "Levels",
        .abbrev(sprintf("\"%s\"", as.character(lost))), f, what,
        if (length(lost) == 1L) "it was" else "they were"))
    }
  }
  notes
}

#' Name the cells of several grouping columns that lost every row
#'
#' Where the cells are the groups compared (\code{\link{anova_welch}},
#' \code{\link{anova_kw}}), a cell can disappear although each of its levels
#' survives in other cells, which \code{.lost_level_notes()} does not see.
#' @param before the rows before dropping.
#' @param after the prepared rows.
#' @param groups grouping columns.
#' @return a note, or \code{character(0)}.
#' @noRd
.lost_cell_note <- function(before, after, groups) {
  if (length(groups) < 2L || nrow(after) == nrow(before)) return(character(0))
  labels <- lapply(groups, function(g) {
    v <- before[[g]]
    lab <- as.character(if (is.factor(v)) v else .as_group_factor(v, g))
    # a level lost altogether has its own note
    lab[!lab %in% levels(after[[g]])] <- NA_character_
    lab
  })
  ok <- stats::complete.cases(as.data.frame(labels, col.names = seq_along(labels)))
  key <- function(cols) do.call(paste, c(unname(cols), sep = " : "))
  had <- unique(key(lapply(labels, `[`, ok)))
  lost <- setdiff(had, key(lapply(after[groups], as.character)))
  if (length(lost) == 0L) return(character(0))
  sprintf("%s %s had no complete rows, so %s dropped from the analysis.",
          if (length(lost) == 1L) "Cell" else "Cells",
          .abbrev(sprintf("\"%s\"", lost)),
          if (length(lost) == 1L) "it was" else "they were")
}

#' Turn a grouping column into a factor whose levels are its distinct values
#'
#' \code{factor()} builds levels from \code{as.character()} of the values. Two
#' distinct values that print the same -- two instants in the repeated hour at
#' the end of daylight saving time, or two doubles equal to 15 significant
#' digits -- would then be merged into one group without a word. Levels are
#' built from the distinct values instead, and labelled with a representation
#' that keeps them apart.
#'
#' Character levels are sorted in the C locale, so the reference level of a
#' character column does not depend on the session's collation. Strings read
#' in a UTF-8 session are often marked with an "unknown" encoding, which the
#' radix sort refuses when they are not ASCII, so a UTF-8 copy is sorted and
#' the original strings are used as the levels.
#' @noRd
.as_group_factor <- function(x, name = "") {
  if (is.character(x)) {
    lev <- unique(x[!is.na(x)])
    lev <- lev[order(enc2utf8(lev), method = "radix")]
    return(factor(x, levels = lev))
  }
  if (is.logical(x)) return(factor(x, levels = c(FALSE, TRUE)[c(FALSE, TRUE) %in% x]))
  u <- sort(unique(x[!is.na(x)]))
  lab <- as.character(u)
  if (anyDuplicated(lab)) {
    lab <- if (inherits(u, "POSIXt")) {
      format(u, "%Y-%m-%d %H:%M:%OS6 %z")
    } else if (is.numeric(u)) {
      format(u, digits = 17L, trim = TRUE)
    } else {
      lab
    }
  }
  if (anyDuplicated(lab)) {
    .stopf("Grouping variable `%s` has distinct values that cannot be told apart once printed (%s). Convert it to character or factor yourself.",
           name, .abbrev(unique(lab[duplicated(lab)])))
  }
  factor(match(x, u), levels = seq_along(u), labels = lab)
}

#' Check that grouping variables are usable
#'
#' @param data prepared data.frame.
#' @param groups character vector of grouping columns.
#' @param min_levels minimum number of levels each variable must have.
#' @param min_n minimum number of observations required in each populated cell.
#' @noRd
.check_groups <- function(data, groups, min_levels = 2L, min_n = 1L) {
  for (g in groups) {
    lv <- nlevels(droplevels(data[[g]]))
    if (lv < min_levels) {
      .stopf("Grouping variable `%s` has %d level(s) in the rows that are analysed (after dropping rows with missing values, or with zero weight); at least %d are required.",
             g, lv, min_levels)
    }
  }
  cell <- .cell_vector(data, groups)
  tab <- table(cell)
  populated <- sum(tab > 0L)
  if (populated < 2L) {
    .stopf("Only %d group combination(s) contain data; at least 2 are required. Populated cell(s): %s.",
           populated, .abbrev(names(tab)[tab > 0L]))
  }
  if (min_n > 1L && any(tab[tab > 0L] < min_n)) {
    small <- names(tab)[tab > 0L & tab < min_n]
    .stopf("%d group combination(s) have fewer than %d observations: %s.",
           length(small), min_n, .abbrev(small))
  }
  invisible(TRUE)
}

#' Build the combined cell factor for a set of grouping variables
#'
#' Unlike a bare \code{interaction()} call this drops level combinations that
#' never occur, so downstream counts of "how many groups are there" match the
#' number of groups that actually contain data.
#'
#' @noRd
.cell_vector <- function(data, groups, sep = " : ") {
  if (length(groups) == 1L) {
    return(droplevels(as.factor(data[[groups]])))
  }
  f <- lapply(groups, function(g) droplevels(as.factor(data[[g]])))
  cell <- droplevels(do.call(interaction, c(f, list(drop = TRUE, sep = sep))))
  # interaction() labels a cell by pasting its levels, so a:"b : c" and
  # "a : b":c get the same label and would be merged into one group. Check the
  # labels against the combinations of level codes they are meant to represent.
  codes <- do.call(paste, c(lapply(f, as.integer), list(sep = "\r")))
  if (length(unique(codes)) != nlevels(cell)) {
    .stopf("The levels of %s produce the same label for different combinations when joined with \"%s\", so distinct groups would be merged. Rename the levels that contain \"%s\".",
           paste(sprintf("`%s`", groups), collapse = ", "), sep, trimws(sep))
  }
  cell
}

#' The level combinations of some factors that hold no rows
#'
#' Only levels that occur in \code{data} are crossed, so an unused factor
#' level does not count as an empty combination. The full grid of level
#' combinations is never built: each observed combination is coded as its
#' position in that grid (the first factor varying fastest, as in
#' \code{expand.grid()}), the empty ones are counted as the positions not
#' observed, and only the first \code{max_labels} of them are labelled.
#' @param max_labels how many empty combinations to label, in grid order.
#' @return list with \code{n_empty}, \code{labels} (the first
#'   \code{max_labels} empty combinations, their levels joined with " : ")
#'   and \code{n_possible}, the number of combinations.
#' @noRd
.empty_cells <- function(data, groups, max_labels = 8L) {
  fs <- lapply(groups, function(g) droplevels(as.factor(data[[g]])))
  nl <- vapply(fs, nlevels, numeric(1))
  n_possible <- prod(nl)
  out <- list(n_empty = 0, labels = character(0), n_possible = n_possible)
  if (length(groups) < 2L || n_possible <= 1) return(out)
  codes <- lapply(fs, as.integer)
  keep <- Reduce(`&`, lapply(codes, function(cd) !is.na(cd)))
  codes <- lapply(codes, function(cd) cd[keep])
  if (n_possible > 2^52) {
    # Positions would not be exact doubles; count only.
    obs <- unique(do.call(paste, c(codes, sep = "\r")))
    out$n_empty <- n_possible - length(obs)
    return(out)
  }
  stride <- cumprod(c(1, nl[-length(nl)]))
  key <- 1 + Reduce(`+`, Map(function(cd, st) (cd - 1) * st, codes, stride))
  obs <- unique(key)
  out$n_empty <- n_possible - length(obs)
  if (out$n_empty <= 0 || max_labels <= 0) return(out)
  # The first k unobserved positions lie among the first length(obs) + k.
  k <- min(max_labels, out$n_empty)
  cand <- seq_len(min(n_possible, length(obs) + k))
  miss <- utils::head(cand[!cand %in% obs], k)
  levs <- lapply(fs, levels)
  parts <- Map(function(lv, st, n) lv[((miss - 1) %/% st) %% n + 1], levs, stride, nl)
  out$labels <- do.call(paste, c(unname(parts), sep = " : "))
  out
}

#' List the empty combinations .empty_cells() found
#' @noRd
.empty_cells_text <- function(ec) {
  shown <- paste(ec$labels, collapse = ", ")
  more <- ec$n_empty - length(ec$labels)
  if (more > 0) {
    shown <- if (length(ec$labels) > 0L) {
      sprintf("%s and %s more", shown, .count_text(more))
    } else "too many to list"
  }
  shown
}

#' A whole number for a note, without scientific notation
#' @noRd
.count_text <- function(x) format(x, scientific = FALSE, big.mark = "", trim = TRUE)

#' Attach the combined cell factor under a non-colliding name
#'
#' @return list with \code{data} (with the new column) and \code{cell} (its name).
#' @noRd
.add_cell <- function(data, groups, sep = " : ", candidate = ".cell") {
  nm <- .safe_name(data, candidate)
  data[[nm]] <- .cell_vector(data, groups, sep = sep)
  list(data = data, cell = nm)
}

#' Summarise counts per populated cell
#'
#' @param freq name of a frequency-weight column, or \code{NULL}. With one,
#'   \code{n} counts the observations the rows stand for and \code{rows} the
#'   rows themselves, as in \code{anova_bin()}'s proportion table. The sums
#'   are matched to the cells by position, never by name: an empty-string
#'   level is a valid name for a group but not for indexing.
#' @noRd
.cell_counts <- function(data, groups, sep = " : ", freq = NULL) {
  cell <- .cell_vector(data, groups, sep = sep)
  tab <- table(cell)
  if (is.null(freq)) {
    return(data.frame(cell = names(tab), n = as.integer(tab),
                      stringsAsFactors = FALSE, row.names = NULL))
  }
  w <- as.numeric(data[[freq]])
  ci <- as.integer(cell)
  n <- vapply(seq_len(nlevels(cell)), function(m) sum(w[ci == m]), numeric(1))
  data.frame(cell = names(tab), n = n,
             rows = as.integer(tab), stringsAsFactors = FALSE,
             row.names = NULL)
}

#' Normalise a family argument the way stats::glm() accepts it
#'
#' \code{glm()} accepts a character string, a function or a family object.
#' Anything downstream that reads \code{family$family} needs the object.
#'
#' @noRd
.as_family <- function(family) {
  if (is.character(family)) {
    if (length(family) != 1L) {
      .stopf("`family` must be a single family name, a family function, or a family object.")
    }
    fn <- tryCatch(get(family, mode = "function", envir = parent.frame(2L)),
                   error = function(e) NULL)
    if (is.null(fn)) {
      .stopf("`family` = \"%s\" is not a known family. See ?family.", family)
    }
    family <- fn()
  }
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) {
    .stopf("`family` must be a single family name, a family function, or a family object; got %s.",
           paste(class(family), collapse = "/"))
  }
  family
}

#' Emit a message only when verbose is TRUE
#'
#' Uses message() so that suppressMessages() works, unlike cat().
#' @noRd
.say <- function(verbose, fmt, ...) {
  if (isTRUE(verbose)) message(sprintf(fmt, ...))
  invisible(NULL)
}

#' Check that a response is something the requested family can model
#'
#' \code{anova_glm()} accepts any family, so the response may legitimately be a
#' factor (binomial) or a matrix of counts. What it must never be is a type the
#' family cannot use at all, or one the plots will choke on later.
#' @param values \code{FALSE} to check only the column's type, which is done
#'   on the input; the levels and values are checked (the default) on the rows
#'   that are analysed, so that a level or value seen only in a dropped row
#'   neither triggers nor hides an error.
#' @noRd
.check_response_for_family <- function(data, response, family, values = TRUE) {
  y <- data[[response]]
  fam <- family$family
  # A two-column successes/failures matrix is a legitimate binomial response
  # for stats::glm(), but the package works one column at a time --
  # .prepare_frame() subsets it as a vector -- so it fails downstream with
  # "(subscript) logical subscript too long". Refuse it here, where the message
  # can say what to do instead. A ONE-column matrix (what scale() returns, and
  # a common way to build a column) is fine: every other function in the
  # package accepts it, and .as_plain_columns() drops the dimension.
  .check_no_matrix_response(data, response)
  if (fam %in% c("binomial", "quasibinomial")) {
    ok <- is.numeric(y) || is.logical(y) || is.factor(y) || is.character(y)
    if (!ok) {
      .stopf("Response `%s` must be numeric, logical, character or a factor for the %s family; it is %s.",
             response, fam, paste(class(y), collapse = "/"))
    }
    if (values && (is.factor(y) || is.character(y))) {
      # Only the number of levels matters here, so they need not be sorted
      # (sorting strings read with an "unknown" encoding fails in the radix
      # sort; .as_group_factor() sorts a UTF-8 copy when the factor is made).
      lv <- if (is.factor(y)) levels(droplevels(y)) else unique(y[!is.na(y)])
      if (length(lv) != 2L) {
        .stopf("Response `%s` has %d observed level(s); a %s model of a factor response needs exactly two. Recode it to a two-level factor, or 0/1, first.",
               response, length(lv), fam)
      }
    }
    return(invisible(TRUE))
  }
  if (!is.numeric(y) && !is.logical(y)) {
    .stopf("Response `%s` must be numeric for the %s family; it is %s. For a two-level factor use family = \"binomial\", or see anova_bin().",
           response, fam, paste(class(y), collapse = "/"))
  }
  if (values && fam == "poisson" && is.numeric(y) &&
      any(y[is.finite(y)] < 0)) {
    .stopf("Response `%s` contains negative values, which a Poisson family cannot model.",
           response)
  }
  invisible(TRUE)
}

#' Refuse a successes/failures (multi-column matrix) response with a message
#' that says what to supply instead
#'
#' Called before .as_plain_columns(), whose generic "supply a single column"
#' message would not mention the weights alternative.
#' @noRd
.check_no_matrix_response <- function(data, response) {
  y <- data[[response]]
  if (is.matrix(y) && ncol(y) > 1L) {
    .stopf("Response `%s` is a %d-column matrix. A successes/failures matrix response is not supported; supply the outcome as one column per row, with `weights` naming the trial counts if the data are aggregated.",
           response, ncol(y))
  }
  invisible(TRUE)
}

#' Abbreviate a long vector of labels for an error message
#' @noRd
.abbrev <- function(x, n = 8L) {
  x <- as.character(x)
  if (length(x) <= n) return(paste(x, collapse = ", "))
  sprintf("%s and %d more", paste(utils::head(x, n), collapse = ", "),
          length(x) - n)
}

#' cbind a labelling column without colliding with what is already there
#' @noRd
.cbind_label <- function(df, name, value) {
  df <- as.data.frame(df)
  nm <- .safe_name(df, name)
  out <- cbind(stats::setNames(data.frame(value, stringsAsFactors = FALSE), nm),
               df)
  row.names(out) <- NULL
  out
}

#' Refuse a column that plays two roles in one analysis
#'
#' A response that is also a grouping variable, or a subject identifier that is
#' also a between-subjects factor, produces an analysis that is either
#' meaningless or silently different from the one asked for. Every function
#' calls this once, with every role it takes.
#'
#' Two names are reserved: \code{car::Anova()} and \code{summary.manova()} label
#' the error row \code{Residuals} and the intercept \code{(Intercept)}, so a
#' column of either name makes their tables ambiguous.
#'
#' @param roles named list; each element is the column name(s) for one role,
#'   and its name is how that role is described in the message.
#' @noRd
.check_roles <- function(roles) {
  roles <- roles[!vapply(roles, is.null, logical(1))]
  seen <- character(0)
  owner <- character(0)
  for (r in names(roles)) {
    for (col in unique(roles[[r]])) {
      hit <- match(col, seen)
      if (!is.na(hit)) {
        .stopf("Column `%s` is given as both %s and %s; a column can play only one role.",
               col, owner[hit], r)
      }
      seen <- c(seen, col)
      owner <- c(owner, r)
    }
  }
  # R expands `.` in a formula to every other column, backticks or not, and
  # reads ..1, ..2 as elements of `...`.
  special <- grep("^[.]$|^[.][.][.]$|^[.][.][0-9]+$", seen, value = TRUE)
  if (length(special) > 0L) {
    .stopf("Column name(s) %s have a special meaning in R formulas and cannot be used. Rename the column.",
           paste(sprintf("`%s`", special), collapse = ", "))
  }
  reserved <- intersect(seen, c("Residuals", "(Intercept)"))
  if (length(reserved) > 0L) {
    .stopf("Column name(s) %s are reserved: the analysis tables use them for the error and intercept rows. Rename the column.",
           paste(sprintf("`%s`", reserved), collapse = ", "))
  }
  invisible(TRUE)
}
