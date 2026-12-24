# Estimated marginal means -------------------------------------------------
#
# One wrapper around emmeans, so that the argument spelling is right in one
# place and a failure is reported rather than silently degraded.

#' Clear the emmeans options that change what a result means
#'
#' \code{emmeans::emm_options()} sets session-wide defaults for the adjustment,
#' sidedness, null value, degrees of freedom and scale of every summary. Left in
#' force, a setting made for some other analysis would silently change
#' \code{$emmeans} and \code{$posthoc} here while the \code{adjust} argument
#' still claimed otherwise. Only the computational limits (such as
#' \code{rg.limit}) are kept, since those are how a user lets a large grid
#' through.
#' @return the previous value of \code{getOption("emmeans")}, for restoring.
#' @noRd
.emm_options_guard <- function() {
  old <- getOption("emmeans")
  limits <- c("rg.limit", "lmer.df", "disable.pbkrtest", "pbkrtest.limit",
              "disable.lmerTest", "lmerTest.limit")
  keep <- old[intersect(names(old), limits)]
  options(emmeans = if (length(keep) > 0L) keep else NULL)
  old
}

#' Build an emmeans grid
#'
#' The covariance argument emmeans accepts is \code{vcov.} with a trailing dot,
#' and passing \code{vcov. = NULL} is an error rather than a no-op, so the
#' argument is only supplied when there is a matrix to supply.
#'
#' Two emmeans defaults are overridden. A covariate with only two distinct
#' values (a 0/1 indicator, say) is by default treated as a factor and
#' averaged over its two values, so the "adjusted" means would be read at
#' 0.5 rather than at the covariate's mean; \code{cov.keep = character(0)}
#' holds every covariate at its mean. And a quasi-likelihood GLM is by default
#' given asymptotic (z) inference, while its own coefficient table and omnibus
#' test use t and F; its residual degrees of freedom are passed so that all
#' three agree.
#'
#' @param fit a fitted model. (Not called \code{model}, so that emmeans' own
#'   \code{model} argument -- afex's univariate or multivariate model -- can be
#'   passed through \code{...}.)
#' @param specs character vector of factor names to marginalise over.
#' @param type \code{"response"} or \code{"link"}.
#' @param vcov_matrix optional covariance matrix (for example from
#'   \code{sandwich::vcovHC}).
#' @param ... further arguments passed to \code{emmeans::emmeans}.
#' @return list with \code{grid} (an \code{emmGrid} or \code{NULL}) and
#'   \code{note} (character, empty on success).
#' @noRd
.emmeans_grid <- function(fit, specs, type = c("response", "link"),
                          vcov_matrix = NULL, ...) {
  type <- match.arg(type)
  old <- .emm_options_guard()
  on.exit(options(emmeans = old), add = TRUE)
  ready <- .emm_ready(fit)
  args <- list(object = ready,
               specs = .formula(NULL, specs, quote_terms = TRUE))
  if (type == "response") args$type <- "response"
  if (!is.null(vcov_matrix)) args$vcov. <- vcov_matrix
  dots <- list(...)
  if (!"cov.keep" %in% names(dots)) args$cov.keep <- character(0)
  if (!"df" %in% names(dots) && inherits(fit, "glm") &&
      .estimates_dispersion(fit)) {
    dfr <- stats::df.residual(fit)
    if (!is.null(dfr) && is.finite(dfr) && dfr >= 1) args$df <- dfr
  }
  args <- c(args, dots)

  # emmeans itself is quiet, but the methods it calls to build a reference
  # grid are not: summary.lm() warns about a perfect fit, for one. Capture
  # rather than suppress, so nothing is lost and nothing reaches the console.
  got <- .collect_conditions(do.call(emmeans::emmeans, args))
  grid <- got$value
  if (inherits(grid, "error")) {
    msg <- conditionMessage(grid)
    if (grepl("rg.limit", msg, fixed = TRUE)) {
      return(list(grid = NULL, note = paste(
        "Estimated marginal means were not computed: the reference grid has more cells than emmeans allows by default.",
        "Raise the limit with emmeans::emm_options(rg.limit = ...) before calling, or set posthoc = FALSE and plots = FALSE.")))
    }
    vars <- tryCatch(all.vars(stats::formula(fit)), error = function(e) NULL)
    if ("pi" %in% vars) {
      msg <- paste(msg, "(emmeans reads a column called `pi` as the number; rename it)")
    }
    return(list(grid = NULL, note = sprintf(
      "Estimated marginal means could not be computed: %s", msg)))
  }
  list(grid = .unit_grid(grid, fit), note = .said_note(got$said, "emmeans"))
}

#' A model emmeans can build an estimability basis for
#'
#' emmeans asks \code{estimability::nonest.basis()} for the basis of the
#' non-estimable functions of a model with aliased coefficients. estimability
#' 2.0 computes it from \code{svd()} of the QR's R factor with every right
#' singular vector, which fails ("infinite or missing values in 'x'") under R
#' 4.6 when the model has more coefficients than rows (an incomplete crossed
#' design whose interaction has many empty cells). The basis is the null
#' space of the weighted model matrix, so it is computed here, from the fit's
#' own QR, and handed to emmeans through the model's QR, which gets a class
#' whose \code{nonest.basis()} method returns it. Nothing else about the fit
#' changes, so every other computation is the one emmeans always does.
#' @noRd
.emm_ready <- function(fit) {
  q <- fit$qr
  if (!inherits(fit, "lm") || !is.qr(q) || !anyNA(stats::coef(fit))) return(fit)
  nb <- .null_basis(fit)
  if (is.null(nb)) return(fit)
  attr(q, "anovakit_nbasis") <- nb
  class(q) <- c("anovakit_qr", class(q))
  fit$qr <- q
  fit
}

#' The null space of a model's weighted model matrix
#'
#' With the pivoted QR X P = Q (R11 R12; 0 0), the null space is spanned by the
#' columns of P (-R11^-1 R12; I). Unlike the small eigenvectors of X'X, this
#' does not square the differences in scale between the columns, so a covariate
#' in very large or very small units is no obstacle.
#' @param scale the basis is that of the matrix with its columns divided by
#'   this.
#' @return a p x (p - rank) matrix with orthonormal columns, rows in the order
#'   of the coefficients, or \code{NULL}.
#' @noRd
.null_basis <- function(fit, scale = NULL) {
  q <- fit$qr
  r <- fit$rank
  p <- ncol(q$qr)
  if (is.null(r) || r < 1L || r >= p || nrow(q$qr) < r) return(NULL)
  one <- seq_len(r)
  R <- q$qr[one, , drop = FALSE]
  B <- tryCatch(backsolve(R[, one, drop = FALSE], R[, -one, drop = FALSE]),
                error = function(e) NULL)
  if (is.null(B) || !all(is.finite(B))) return(NULL)
  nb <- matrix(0, p, p - r)
  nb[q$pivot, ] <- rbind(-B, diag(p - r))
  if (!is.null(scale)) nb <- nb * scale
  # unit columns first, so that the rank decision in qr() is about direction
  nb <- sweep(nb, 2L, sqrt(colSums(nb^2)), "/")
  nb <- qr.Q(qr(nb))
  rownames(nb) <- colnames(q$qr)[order(q$pivot)]
  nb
}

#' The root mean square of each column of a fit's model matrix
#' @return numeric, 1 for a column of zeros; \code{NULL} without a matrix.
#' @noRd
.column_size <- function(fit) {
  X <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  if (is.null(X)) return(NULL)
  w <- if (inherits(fit, "glm")) fit$prior.weights else fit$weights
  if (length(w) == nrow(X)) X <- X[w > 0, , drop = FALSE]
  # by the largest entry first, so that squaring cannot under- or overflow
  top <- apply(abs(X), 2L, max)
  top[top == 0] <- 1
  D <- top * sqrt(colMeans(sweep(X, 2L, top, "/")^2))
  D[D == 0] <- 1
  D
}

#' Which rows of a model matrix give an estimable mean under a fit
#' @param X rows in the columns of the fit's own model matrix.
#' @noRd
.estimable_rows <- function(fit, X) {
  if (!anyNA(stats::coef(fit))) return(rep(TRUE, nrow(X)))
  D <- .column_size(fit)
  nb <- if (is.null(D)) NULL else .null_basis(fit, scale = D)
  if (is.null(nb)) return(rep(TRUE, nrow(X)))
  X <- sweep(X, 2L, D, "/")
  rowSums((X %*% nb)^2) < 1e-8 * rowSums(X^2)
}

#' Express a grid in coefficients of columns of unit size
#'
#' emmeans calls a linear function x'b estimable when the part of x in the
#' null space is below 1e-8 of x'x. That depends on the units of the columns:
#' a covariate held at 50000 swamps the 0/1 columns of an empty cell, whose
#' mean is then reported although the data say nothing about it, and one
#' measured in very small units loses its slopes. The same functions of the
#' same model are therefore written for the model matrix with every column
#' divided by its root mean square. Estimates and standard errors are
#' unchanged; only aliased fits are touched, as nothing else is checked.
#' @param grid an \code{emmGrid} built from \code{fit}.
#' @noRd
.unit_grid <- function(grid, fit) {
  if (!inherits(fit, "lm") || inherits(fit, "mlm") || !is.qr(fit$qr)) return(grid)
  co <- stats::coef(fit)
  ok <- !is.na(co)
  if (all(ok) || length(grid@bhat) != length(co) ||
      ncol(grid@linfct) != length(co) || nrow(grid@V) != sum(ok)) {
    return(grid)
  }
  D <- .column_size(fit)
  if (is.null(D)) return(grid)
  nb <- .null_basis(fit, scale = D)
  if (is.null(nb)) return(grid)
  # x'x has an absolute floor in emmeans' rule, which a slope per unit of a
  # covariate in large units falls below, so the functions get unit size too.
  size <- sqrt(max(rowSums(sweep(grid@linfct, 2L, D, "/")^2), na.rm = TRUE))
  if (is.finite(size) && size > 0) D <- D * size
  grid@linfct <- sweep(grid@linfct, 2L, D, "/")
  grid@bhat <- grid@bhat * D
  grid@V <- grid@V * outer(D[ok], D[ok])
  grid@nbasis <- nb
  grid
}

#' @exportS3Method estimability::nonest.basis
nonest.basis.anovakit_qr <- function(x, ...) attr(x, "anovakit_nbasis")

#' Standard column names used across the package
#'
#' emmeans names its estimate column \code{emmean}, \code{response},
#' \code{rate} or \code{ratio} depending on the link and the request, and its
#' interval columns \code{lower.CL}/\code{upper.CL} or
#' \code{asymp.LCL}/\code{asymp.UCL} depending on the degrees of freedom. Both
#' are normalised here so that callers see one set of names.
#'
#' A grouping column may already be called \code{se}, \code{df} or
#' \code{conf_low}. Renaming onto it would leave the group labels sitting under
#' a statistic's name -- so when a target is taken by a column that is not
#' itself being renamed, the statistic gets an \code{emm_} prefix instead, and
#' the collision is reported so nobody has to notice it from the column order.
#'
#' @param protect grouping columns of this table, kept as they are.
#' @param reserve names no statistic may be renamed onto, although this table
#'   need not hold them (the other factors' columns, when per-factor tables
#'   are stacked). A reserved name that is not protected is not a grouping
#'   column of this table: a column of that name is emmeans' own statistic
#'   and is renamed like any other.
#' @return the data frame, with a \code{"renamed"} attribute naming any column
#'   that had to take a prefixed name.
#' @noRd
.normalise_emm_names <- function(df, protect = character(0), reserve = protect) {
  df <- as.data.frame(df)
  ren <- c(
    emmean = "estimate", response = "estimate", rate = "estimate",
    ratio = "estimate", prob = "estimate", odds.ratio = "estimate",
    SE = "se", df = "df",
    lower.CL = "conf_low", upper.CL = "conf_high",
    asymp.LCL = "conf_low", asymp.UCL = "conf_high",
    LCL = "conf_low", UCL = "conf_high",
    t.ratio = "statistic", z.ratio = "statistic",
    p.value = "p_value", null = "null"
  )
  nm <- names(df)
  # A grouping column may itself be called `df`, `se` or `estimate`. It is not
  # an emmeans statistic and must not be renamed or written over. emmeans puts
  # the grid's factor columns first, so protect the FIRST occurrence of each
  # protected name only: a second column of the same name is emmeans' own
  # statistic and still needs a distinct name.
  protect_idx <- vapply(intersect(protect, nm), function(p) match(p, nm),
                        integer(1))
  idx <- which(nm %in% names(ren) & !(seq_along(nm) %in% protect_idx))
  if (length(idx) == 0L) return(df)

  # Columns that are staying put: anything not being renamed, protected
  # grouping columns included. A protected name is reserved even when this
  # table does not hold it: the per-factor tables of an additive model are
  # stacked with every grouping column, and a statistic called like another
  # factor would be written over by that factor's placeholder.
  fixed <- union(nm[-idx], union(protect, reserve))
  displaced <- character(0)
  new <- nm
  for (i in idx) {
    target <- unname(ren[nm[i]])
    if (target %in% fixed || target %in% new[-i]) {
      prefixed <- paste0("emm_", target)
      k <- 1L
      while (prefixed %in% c(fixed, new[-i])) {
        k <- k + 1L
        prefixed <- paste0("emm_", target, k)
      }
      displaced <- c(displaced, sprintf("%s -> %s", target, prefixed))
      new[i] <- prefixed
    } else {
      new[i] <- target
    }
  }
  names(df) <- new
  # emmeans' summary carries a subclass whose print method reads attributes that
  # no longer describe these columns. Once renamed, this is a plain data frame.
  df <- as.data.frame(unclass(df)[names(df)], stringsAsFactors = FALSE)
  names(df) <- new
  if (length(displaced) > 0L) attr(df, "renamed") <- displaced
  df
}

#' The note describing any emmeans column that had to be renamed
#' @noRd
.renamed_note <- function(df) {
  r <- attr(df, "renamed")
  if (is.null(r)) return(character(0))
  sprintf("A grouping column shares its name with a result column, so the result column was renamed (%s). The grouping column is unchanged.",
          paste(r, collapse = "; "))
}

#' The note explaining an empty \code{$posthoc}
#'
#' \code{posthoc = FALSE} is an efficiency switch, not a silent one. Without a
#' note the caller cannot tell a suppressed comparison from one that could not
#' be computed: both leave \code{$posthoc} \code{NULL}.
#'
#' @param n_cells number of estimable cells, or \code{NA} when unknown.
#' @param each how many times the full set of comparisons would have been made
#'   (one per response, in \code{\link{anova_manova}}).
#' @param extra anything else to append to the sentence.
#' @param n_comparisons the number of comparisons, when it is not
#'   \code{choose(n_cells, 2)} (per-factor comparisons, for instance).
#' @noRd
.no_posthoc_note <- function(n_cells = NA_integer_, each = 1L, extra = NULL,
                             n_comparisons = NULL) {
  n <- if (!is.null(n_comparisons)) {
    n_comparisons * each
  } else if (!is.na(n_cells) && n_cells >= 2L) {
    # choose() returns a double, and sprintf("%d", ) rejects anything above
    # .Machine$integer.max -- which choose(65537, 2) exceeds. Many groups is
    # the exact case this switch exists for, so it must not be the case that
    # breaks the message.
    choose(n_cells, 2L) * each
  } else {
    NA_real_
  }
  base <- if (!is.na(n) && n >= 1) {
    sprintf("Pairwise comparisons were not computed (posthoc = FALSE); there would have been %s.",
            format(n, scientific = FALSE, big.mark = ""))
  } else {
    "Pairwise comparisons were not computed (posthoc = FALSE)."
  }
  paste(c(base, extra), collapse = " ")
}

#' Summarise an emmeans grid into a tidy data frame
#'
#' @param grid an \code{emmGrid}.
#' @param conf_level confidence level.
#' @return list with \code{table} (data.frame or \code{NULL}), \code{note},
#'   and \code{mesg}, the annotations emmeans prints under a summary (which
#'   factors were averaged over, for instance) and which \code{as.data.frame()}
#'   discards.
#' @noRd
.emmeans_table <- function(grid, conf_level = 0.95, protect = character(0),
                           reserve = protect) {
  if (is.null(grid)) return(list(table = NULL, note = character(0), mesg = character(0)))
  old <- .emm_options_guard()
  on.exit(options(emmeans = old), add = TRUE)
  s <- tryCatch(
    suppressWarnings(suppressMessages(
      summary(grid, infer = c(TRUE, FALSE), level = conf_level))),
    error = function(e) e)
  if (inherits(s, "error")) {
    return(list(table = NULL, mesg = character(0), note = sprintf(
      "Estimated marginal means could not be summarised: %s",
      conditionMessage(s))))
  }
  tab <- .normalise_emm_names(as.data.frame(s), protect = protect,
                              reserve = reserve)
  list(table = tab, note = .renamed_note(tab),
       mesg = as.character(attr(s, "mesg")))
}

#' Pairwise contrasts from an emmeans grid
#'
#' Uses \code{emmeans::contrast()}. \code{emmeans::pairs} is not an exported
#' object, so calling it fails.
#'
#' The table carries both the unadjusted p-value (\code{p_value}) and the
#' multiplicity-adjusted one (\code{p_adjusted}), with the method in
#' \code{adjustment}, which is the layout \code{\link{anova_welch}} and
#' \code{\link{anova_kw}} use as well. The intervals are emmeans' adjusted
#' (simultaneous) intervals. emmeans cannot turn a step-down method such as
#' Holm or Benjamini-Hochberg into intervals and uses Bonferroni for them
#' instead; when that happens a note says so.
#'
#' @param grid an \code{emmGrid}.
#' @param adjust multiplicity adjustment passed to \code{emmeans::contrast}.
#' @param conf_level confidence level.
#' @param ratios \code{TRUE} for a log or logit link on the response scale,
#'   where emmeans back-transforms contrasts to ratios.
#' @param regrid \code{TRUE} to compare on the response scale for a link that
#'   emmeans cannot express as ratios (inverse, probit, square root, ...).
#'   Without it the contrasts would be differences on the link scale.
#' @noRd
#
# No `protect` here. A pairwise contrast table has no grouping columns -- the
# groups have been contrasted away into a `contrast` column -- so a name in
# `protect` can only match emmeans' own statistic, which then escapes
# normalisation and leaves the schema inconsistent between functions.
.emmeans_pairs <- function(grid, adjust = "tukey", conf_level = 0.95,
                           ratios = FALSE, regrid = FALSE) {
  if (is.null(grid)) return(list(table = NULL, note = character(0)))
  old <- .emm_options_guard()
  on.exit(options(emmeans = old), add = TRUE)
  if (regrid) {
    rg <- tryCatch(suppressWarnings(suppressMessages(emmeans::regrid(grid))),
                   error = function(e) e)
    if (inherits(rg, "error")) {
      return(list(table = NULL, note = sprintf(
        "Pairwise comparisons could not be computed on the response scale: %s",
        conditionMessage(rg))))
    }
    grid <- rg
  }
  ct <- tryCatch(
    suppressWarnings(suppressMessages(
      emmeans::contrast(grid, method = "pairwise", adjust = adjust))),
    error = function(e) e)
  if (inherits(ct, "error")) {
    return(list(table = NULL, note = sprintf(
      "Pairwise comparisons could not be computed: %s", conditionMessage(ct))))
  }
  # Scheffe's adjustment covers every combination of the comparisons made, so
  # its rank is that of the estimable ones. emmeans would count the others too.
  dots <- list()
  if (identical(adjust, "scheffe")) {
    est <- tryCatch(suppressWarnings(suppressMessages(stats::predict(ct))),
                    error = function(e) NULL)
    if (length(est) == nrow(ct@linfct) && anyNA(est) && !all(is.na(est))) {
      dots$scheffe.rank <- qr(ct@linfct[!is.na(est), , drop = FALSE])$rank
    }
  }
  s <- tryCatch(
    suppressWarnings(suppressMessages(
      do.call(summary, c(list(ct, infer = c(TRUE, TRUE), level = conf_level,
                              adjust = adjust), dots)))),
    error = function(e) e)
  raw <- tryCatch(
    suppressWarnings(suppressMessages(
      summary(ct, infer = c(FALSE, TRUE), adjust = "none"))),
    error = function(e) e)
  if (inherits(s, "error") || inherits(raw, "error")) {
    err <- if (inherits(s, "error")) s else raw
    return(list(table = NULL, note = sprintf(
      "Pairwise comparisons could not be summarised: %s", conditionMessage(err))))
  }
  out <- .normalise_emm_names(as.data.frame(s))
  note <- .renamed_note(out)
  if ("contrast" %in% names(out)) {
    out$contrast <- .ratio_labels(out$contrast, ct@grid$contrast)
  }
  if (ratios && "estimate" %in% names(out) && !"ratio" %in% names(out)) {
    names(out)[names(out) == "estimate"] <- "ratio"
  }
  if ("p_value" %in% names(out)) {
    pos <- match("p_value", names(out))
    adj <- out$p_value
    out$p_value <- as.data.frame(raw)[["p.value"]]
    out <- data.frame(out[seq_len(pos)], p_adjusted = adj, adjustment = adjust,
                      out[-seq_len(pos)], stringsAsFactors = FALSE,
                      check.names = FALSE)
  }
  mesg <- as.character(attr(s, "mesg"))
  ci_line <- grep("^Conf-level adjustment:", mesg, value = TRUE)
  ci_method <- if (length(ci_line) > 0L) {
    sub("^Conf-level adjustment: ([^ ]+) method.*$", "\\1", ci_line[1L])
  } else {
    "none"
  }
  p_method <- if (identical(adjust, "none")) "none" else adjust
  # A single comparison needs no adjustment, so emmeans reports none for its
  # interval; that is not a mismatch with the p-value method.
  if (NROW(out) > 1L && !identical(ci_method, p_method) &&
      !(p_method == "tukey" && ci_method %in% c("tukey", "none"))) {
    note <- c(note, sprintf(
      "The comparison intervals use the %s adjustment while the p-values use %s: emmeans cannot turn %s into intervals.",
      ci_method, p_method, p_method))
  }
  list(table = out, note = note)
}

#' Ratio labels that keep the level labels intact
#'
#' For a log or logit link emmeans labels a back-transformed contrast by
#' replacing every " - " in its link-scale label with " / ", including those
#' inside a level label: "(a - b) - c" becomes "(a / b) / c", and a level
#' "a - b" can no longer be told from a level "a / b". Only the separator
#' between the two sides is replaced here, the one outside every pair of
#' parentheses. A label is left as emmeans gave it unless it is exactly the
#' blanket rewrite of the link-scale label and that has one such separator.
#' @param shown the contrast labels of the summary.
#' @param link the link-scale labels, in the same order.
#' @noRd
.ratio_labels <- function(shown, link) {
  was_factor <- is.factor(shown)
  shown_chr <- as.character(shown)
  link <- as.character(link)
  if (length(link) != length(shown_chr) || identical(shown_chr, link)) return(shown)
  fixed <- vapply(seq_along(link), function(i) {
    l <- link[i]
    if (is.na(l) || !identical(gsub(" - ", " / ", l, fixed = TRUE), shown_chr[i])) {
      return(shown_chr[i])
    }
    ch <- strsplit(l, "", fixed = TRUE)[[1L]]
    depth <- cumsum((ch == "(") - (ch == ")"))
    at <- gregexpr(" - ", l, fixed = TRUE)[[1L]]
    top <- at[at > 0L & depth[pmax(at, 1L)] == 0L]
    if (length(top) != 1L) return(shown_chr[i])
    paste0(substr(l, 1L, top - 1L), " / ", substr(l, top + 3L, nchar(l)))
  }, character(1))
  if (was_factor) factor(fixed, levels = unique(fixed)) else fixed
}

#' Note the empty level combinations an additive model averages over
#'
#' With every coefficient estimable, an additive model estimates every level
#' combination, the empty ones by extrapolation from the main effects, and
#' each factor's marginal means average over them. With aliased coefficients
#' -- one grouping factor nested in another, for one -- some empty
#' combinations are not estimable; emmeans then averages a nested factor over
#' the observed combinations only, and a mean that would need such a cell is
#' not estimable (and left out, with its own note). Which empty combinations
#' are estimable is read from the reference grid without nesting, and only
#' when some coefficient is aliased, so the full grid is not built otherwise.
#' @return a note, or \code{character(0)}.
#' @noRd
.additive_empty_note <- function(model, data, groups) {
  ec <- .empty_cells(data, groups)
  if (ec$n_empty <= 0) return(character(0))
  head <- sprintf("%s of the %s possible group combination(s) contain no data",
                  .count_text(ec$n_empty), .count_text(ec$n_possible))
  extrap <- "The additive model still estimates them from the main effects, so the marginal means in $emmeans, which average over them, rely on there being no interaction."
  cf <- tryCatch(stats::coef(model), error = function(e) NULL)
  if (is.null(cf) || !anyNA(cf)) {
    return(sprintf("%s: %s. %s", head, .empty_cells_text(ec), extrap))
  }
  est <- .cell_estimable(model, groups)
  all_empty <- if (is.null(est)) NULL else .empty_cells(data, groups, max_labels = Inf)
  ok <- if (is.null(all_empty)) NULL else est[all_empty$labels]
  if (is.null(ok) || anyNA(ok)) {
    return(sprintf(
      "%s: %s. Some coefficients of the model are aliased, so not every one of them need be estimable; the notes on the marginal means say which means could not be computed.",
      head, .empty_cells_text(ec)))
  }
  lab <- names(ok)
  nonest <- sprintf(
    "The additive model cannot estimate %s, because coefficients of the model are aliased (as when one grouping factor is nested in another)%s. No marginal mean in $emmeans averages over %s: emmeans averages a factor nested in another over the observed combinations only, and a mean that would need one of them is left out (see the other notes).",
    if (all(!ok)) "them" else sprintf("%d of them", sum(!ok)),
    if (all(!ok)) "" else paste0(": ", .abbrev(lab[!ok])),
    if (all(!ok)) "them" else "these")
  if (all(!ok)) {
    return(sprintf("%s: %s. %s", head, .abbrev(lab), nonest))
  }
  if (all(ok)) {
    return(sprintf("%s: %s. %s", head, .abbrev(lab), extrap))
  }
  sprintf("%s. %d of them the additive model estimates from the main effects: %s; the marginal means in $emmeans that average over these rely on there being no interaction. %s",
          head, sum(ok), .abbrev(lab[ok]), nonest)
}

#' Which level combinations of the grouping factors a model can estimate
#' @return named logical (names: the levels joined with " : "), or NULL when
#'   the reference grid could not be built.
#' @noRd
.cell_estimable <- function(model, groups) {
  old <- .emm_options_guard()
  on.exit(options(emmeans = old), add = TRUE)
  got <- .collect_conditions(emmeans::ref_grid(.emm_ready(model), nesting = NULL,
                                               cov.keep = character(0)))
  rg <- got$value
  if (inherits(rg, "error") || !all(groups %in% names(rg@grid))) return(NULL)
  rg <- .unit_grid(rg, model)
  p <- tryCatch(suppressWarnings(suppressMessages(stats::predict(rg))),
                error = function(e) NULL)
  if (is.null(p) || length(p) != nrow(rg@grid)) return(NULL)
  key <- do.call(paste, c(unname(lapply(rg@grid[groups], as.character)), sep = " : "))
  vapply(split(!is.na(p), factor(key, levels = unique(key))), all, logical(1))
}

#' Marginal means and pairwise comparisons for the grouping factors of a model
#'
#' When the grouping factors enter a model additively, a comparison between
#' two cells of their grid is a sum of main-effect differences, and every
#' main-effect difference is repeated once for each level of the other
#' factors. Tukey-adjusting all of those cell pairs inflates the family (and
#' the running time grows with the fourth power of the number of cells) for
#' comparisons that are not separately informative. For an additive model the
#' marginal means and comparisons are therefore computed for each factor on
#' its own, averaged over the others, with one multiplicity family per factor.
#' When the model contains interactions among the grouping factors the cell
#' grid is used.
#'
#' Cells of the grid that contain no data are either not estimable (dropped,
#' with a note) or, under a model without the full interaction, estimated by
#' extrapolation from the other cells (kept, with a note naming them). In an
#' additive model the per-factor means average over such cells, and a note
#' names them too. A mean that is not estimable although it has data (an
#' aliased coefficient, such as the slope of a covariate that is constant within
#' a group under group-specific slopes) is dropped from the table, on either
#' path, with a note naming it, and so is any comparison that is not estimable.
#' Comparisons are computed among the estimable cells only, so that a
#' family-wide adjustment (Scheffe's rank, for one) counts only them.
#'
#' @param model fitted model.
#' @param groups grouping factor names.
#' @param additive does the model contain no interaction among \code{groups}?
#' @param data the analysed frame, used to find the observed cells.
#' @param link the link of a GLM, which decides how comparisons are expressed.
#' @param max_comparisons skip the comparisons, with a note, above this many.
#' @return list with \code{grid} (an \code{emmGrid}, or a named list of them
#'   when per factor), \code{table}, \code{posthoc}, \code{notes} and
#'   \code{per_factor}.
#' @noRd
.emm_block <- function(model, groups, additive = FALSE, type = "response",
                       vcov_matrix = NULL, conf_level = 0.95, adjust = "tukey",
                       posthoc = TRUE, link = "identity", data = NULL,
                       max_comparisons = 5000L, n_each = 1L, ...) {
  notes <- character(0)
  per_factor <- isTRUE(additive) && length(groups) > 1L
  ratios <- type == "response" && link %in% c("log", "logit")
  regrid <- type == "response" && !link %in% c("identity", "log", "logit")

  if (per_factor) {
    # A level combination with no data is still in the grid each factor's
    # means average over when the additive model can estimate it.
    if (!is.null(data) && all(groups %in% names(data))) {
      notes <- c(notes, .additive_empty_note(model, data, groups))
    }
    grids <- stats::setNames(vector("list", length(groups)), groups)
    tabs <- list()
    nonest_lab <- character(0)
    for (g in groups) {
      e <- .emmeans_grid(model, g, type = type, vcov_matrix = vcov_matrix, ...)
      notes <- c(notes, e$note)
      grids[g] <- list(e$grid)
      # Only g is a column of g's table. Protecting every grouping name would
      # keep emmeans' own `SE`, `df` or `rate` from being renamed whenever
      # another factor is called that, and stacking would then write that
      # factor's NA placeholder over the statistic. The other names are still
      # reserved, so no statistic is renamed onto one of them.
      t <- .emmeans_table(e$grid, conf_level, protect = g, reserve = groups)
      notes <- c(notes, t$note)
      if (!is.null(t$table)) {
        # A factor's marginal mean averages over the other factors' cells, so
        # one non-estimable cell makes it non-estimable too (see the cell path
        # below); such rows are dropped and named rather than kept as NA.
        ec <- .emm_col(t$table, "estimate", groups)
        na_est <- if (is.null(ec)) FALSE else is.na(t$table[[ec]])
        if (any(na_est)) {
          nonest_lab <- c(nonest_lab, sprintf(
            "%s = %s", g, as.character(t$table[[g]][na_est])))
          at <- attributes(t$table)[c("renamed")]
          t$table <- t$table[!na_est, , drop = FALSE]
          row.names(t$table) <- NULL
          if (!is.null(at$renamed)) attr(t$table, "renamed") <- at$renamed
        }
        if (nrow(t$table) > 0L) tabs[[g]] <- t$table
      }
    }
    if (length(nonest_lab) > 0L) notes <- c(notes, .nonest_note(nonest_lab))
    table <- NULL
    term_col <- NULL
    if (length(tabs) > 0L) {
      stat_cols <- unique(unlist(lapply(tabs, function(t) setdiff(names(t), groups))))
      tabs <- lapply(names(tabs), function(g) {
        t <- tabs[[g]]
        for (h in groups) t[[h]] <- if (h == g) as.character(t[[h]]) else NA_character_
        for (sc in setdiff(stat_cols, names(t))) t[[sc]] <- NA
        t <- t[c(groups, stat_cols)]
        .cbind_label(t, "term", g)
      })
      table <- do.call(rbind, tabs)
      row.names(table) <- NULL
      term_col <- names(table)[1L]
      attr(table, "per_factor") <- TRUE
      attr(table, "term_col") <- term_col
    }
    if (!is.null(table)) {
      notes <- c(notes, sprintf(
        "The grouping factors enter the model additively, so $emmeans and $posthoc are reported for each factor separately, averaged over the others (column `%s`), and each factor's comparisons are a separate multiplicity family. Set interaction = TRUE to compare cells instead.",
        term_col))
    }
    k <- vapply(grids, function(gr) if (is.null(gr)) 0L else nrow(summary(gr)), integer(1))
    n_comp <- sum(vapply(groups, function(g) .n_estimable_pairs(grids[[g]], k[[g]]),
                         numeric(1)))
    ph <- NULL
    if (!posthoc) {
      notes <- c(notes, .no_posthoc_note(n_comparisons = n_comp, each = n_each))
    } else if (all(k == 0L)) {
      notes <- c(notes, .no_emm_posthoc_note())
    } else if (n_comp * n_each > max_comparisons) {
      notes <- c(notes, .too_many_note(n_comp * n_each, max_comparisons, n_each))
    } else {
      phs <- list()
      for (g in groups) {
        if (is.null(grids[[g]]) || k[[g]] < 2L) next
        pr <- .emmeans_pairs(grids[[g]], adjust = adjust, conf_level = conf_level,
                             ratios = ratios, regrid = regrid)
        notes <- c(notes, pr$note)
        pt <- .drop_nonest_pairs(pr$table)
        if (!is.null(pt)) phs[[g]] <- .cbind_label(pt, "term", g)
      }
      if (length(phs) > 0L) {
        ph <- do.call(rbind, unname(phs))
        row.names(ph) <- NULL
      }
    }
    return(list(grid = grids, table = table, posthoc = ph,
                notes = unique(notes), per_factor = TRUE))
  }

  e <- .emmeans_grid(model, groups, type = type, vcov_matrix = vcov_matrix, ...)
  notes <- c(notes, e$note)
  t <- .emmeans_table(e$grid, conf_level, protect = groups)
  notes <- c(notes, t$note)
  table <- t$table
  est_col <- if (!is.null(table)) .emm_col(table, "estimate", groups) else NULL

  # Cells of the grid that hold no data.
  if (!is.null(table) && !is.null(data) && length(groups) > 1L &&
      all(groups %in% names(data)) && all(groups %in% names(table))) {
    key_t <- do.call(paste, c(lapply(table[groups], as.character), sep = "\r"))
    key_d <- unique(do.call(paste, c(lapply(data[groups], as.character), sep = "\r")))
    empty <- !key_t %in% key_d
    if (any(empty)) {
      lab <- do.call(paste, c(lapply(table[empty, groups, drop = FALSE], as.character),
                              sep = " : "))
      est_na <- if (is.null(est_col)) rep(TRUE, nrow(table)) else is.na(table[[est_col]])
      nonest <- empty & est_na
      if (any(nonest)) {
        notes <- c(notes, sprintf(
          "%d level combination(s) contain no data and are not estimable under this model, so they are left out of $emmeans and $posthoc: %s.",
          sum(nonest), .abbrev(lab[nonest[empty]])))
      }
      if (any(empty & !nonest)) {
        notes <- c(notes, sprintf(
          "%d level combination(s) contain no data; their marginal means are extrapolated from the other cells under the fitted model rather than observed: %s.",
          sum(empty & !nonest), .abbrev(lab[!nonest[empty]])))
      }
      keep <- !nonest
      at <- attributes(table)[c("renamed")]
      table <- table[keep, , drop = FALSE]
      row.names(table) <- NULL
      if (!is.null(at$renamed)) attr(table, "renamed") <- at$renamed
    }
  }
  if (!is.null(table) && !is.null(est_col)) {
    # A cell that holds data can still be non-estimable: in an ANCOVA with
    # group-specific slopes, a covariate that is constant within the cell
    # leaves its slope, and so its mean at the covariate mean, undetermined.
    # Such cells are dropped too, and named, as the empty ones are above.
    na_est <- is.na(table[[est_col]])
    if (any(na_est)) {
      lab <- do.call(paste, c(lapply(table[na_est, groups, drop = FALSE],
                                     as.character), sep = " : "))
      notes <- c(notes, .nonest_note(lab))
      if (posthoc && sum(!na_est) < 2L) {
        notes <- c(notes, "Pairwise comparisons were not computed because fewer than two marginal means are estimable.")
      }
      at <- attributes(table)[c("renamed")]
      table <- table[!na_est, , drop = FALSE]
      row.names(table) <- NULL
      if (!is.null(at$renamed)) attr(table, "renamed") <- at$renamed
    }
  }

  n_cells <- NROW(table)
  n_comp <- choose(n_cells, 2L)
  ph <- NULL
  if (!posthoc) {
    notes <- c(notes, .no_posthoc_note(n_cells, each = n_each))
  } else if (is.null(table)) {
    notes <- c(notes, .no_emm_posthoc_note())
  } else if (n_cells >= 2L && n_comp * n_each > max_comparisons) {
    notes <- c(notes, .too_many_note(n_comp * n_each, max_comparisons, n_each))
  } else if (n_cells >= 2L) {
    # Contrast only the estimable cells. A non-estimable cell left in the grid
    # gives NA comparisons that are dropped below, but it still counts in the
    # family emmeans adjusts over: Scheffe's rank would be that of the full
    # grid, and every adjusted p-value and interval too conservative.
    pgrid <- e$grid
    est <- tryCatch(suppressWarnings(suppressMessages(stats::predict(pgrid))),
                    error = function(err) NULL)
    if (!is.null(est) && length(est) == nrow(pgrid@grid) && any(is.na(est))) {
      pgrid <- pgrid[which(!is.na(est))]
    }
    pr <- .emmeans_pairs(pgrid, adjust = adjust, conf_level = conf_level,
                         ratios = ratios, regrid = regrid)
    notes <- c(notes, pr$note)
    ph <- .drop_nonest_pairs(pr$table)
  }
  list(grid = e$grid, table = table, posthoc = ph, notes = unique(notes),
       per_factor = FALSE)
}

#' How many pairwise comparisons of a grid's means are estimable
#'
#' Two means that are not estimable can still have an estimable difference, so
#' with such means the differences themselves are checked.
#' @noRd
.n_estimable_pairs <- function(grid, k) {
  if (is.null(grid) || k < 2L) return(0)
  est <- tryCatch(suppressWarnings(suppressMessages(stats::predict(grid))),
                  error = function(e) NULL)
  nb <- grid@nbasis
  if (is.null(est) || !anyNA(est) || !is.matrix(nb) || anyNA(nb) ||
      nrow(grid@linfct) != k || k > 1000L) {
    return(choose(k, 2L))
  }
  # Differences are estimable between means with the same undetermined part.
  L <- grid@linfct
  L[is.na(L)] <- 0
  d2 <- as.matrix(stats::dist(L %*% nb))^2
  sum(d2[upper.tri(d2)] < 1e-8 * mean(rowSums(L^2)))
}

#' Drop the comparisons emmeans marks as non-estimable
#'
#' A comparison between a non-estimable mean and another is usually
#' non-estimable too, but not always (the undetermined part can cancel in the
#' difference), so the rows are filtered on their own estimate.
#' @return the table without those rows, or \code{NULL} when none is left.
#' @noRd
.drop_nonest_pairs <- function(ph) {
  if (is.null(ph)) return(NULL)
  ec <- intersect(c("estimate", "ratio", "emm_estimate"), names(ph))[1L]
  if (!is.na(ec)) ph <- ph[!is.na(ph[[ec]]), , drop = FALSE]
  row.names(ph) <- NULL
  if (nrow(ph) == 0L) NULL else ph
}

#' The note for marginal means that hold data but are not estimable
#' @noRd
.nonest_note <- function(lab) {
  sprintf("The marginal mean(s) of %s are not estimable under this model although there are data for them (a coefficient they depend on is aliased, as when a covariate whose slope differs by group is constant within a group), so they are left out of $emmeans; $posthoc keeps only the comparisons that are estimable.",
          .abbrev(lab))
}

#' The notes for comparisons and a plot that need marginal means which could
#' not be computed
#'
#' Without them a NULL \code{$posthoc} or a missing \code{$plots$emmeans}
#' looks the same as one that was never requested.
#' @noRd
.no_emm_posthoc_note <- function() {
  "Pairwise comparisons were not computed because the estimated marginal means they are built on could not be computed."
}

#' @noRd
.no_emm_plot_note <- function() {
  "The plot of estimated marginal means was skipped because the marginal means could not be computed."
}

#' The note for comparisons skipped because there would be too many
#'
#' @param each how many times the set of comparisons would be made (one per
#'   response in \code{\link{anova_manova}}). The limit counts them all, so the
#'   note says so; and there the top-level \code{$emmeans_object} is
#'   \code{NULL}, the grids being under \code{$univariate[[response]]}.
#' @noRd
.too_many_note <- function(n, limit, each = 1L) {
  fmt <- function(x) format(x, scientific = FALSE, big.mark = ",", decimal.mark = ".")
  sprintf("Pairwise comparisons were skipped: there would be %s%s, more than the %s this function computes by default (the time and memory emmeans needs grow with the fourth power of the number of cells). Compare a subset with emmeans::contrast() on %s, or set posthoc = FALSE.",
          fmt(n),
          if (each > 1) sprintf(" (%s for each of the %d responses)",
                                fmt(n / each), as.integer(each)) else "",
          format(limit, big.mark = ",", decimal.mark = "."),
          if (each > 1) "$univariate[[response]]$emmeans_object" else "$emmeans_object")
}

#' Multiplicity adjustment methods accepted by emmeans
#'
#' \code{"mvt"} is deliberately absent: it is computed by simulation, so it
#' returns a slightly different p-value on every call and consumes the caller's
#' random stream. \code{"tukey"} and \code{"sidak"} give deterministic answers
#' for the same problems.
#' @noRd
.adjust_choices <- function() {
  c("tukey", "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr",
    "none", "sidak", "scheffe", "dunnettx")
}

#' Validate a multiplicity adjustment against a known set
#' @noRd
.check_adjust <- function(adjust, allowed, arg = "adjust") {
  if (!is.character(adjust) || length(adjust) != 1L || is.na(adjust)) {
    .stopf("`%s` must be a single character string.", arg)
  }
  if (!adjust %in% allowed) {
    .stopf("`%s` must be one of: %s; got \"%s\".",
           arg, paste(allowed, collapse = ", "), adjust)
  }
  invisible(adjust)
}

#' Robust covariance matrix, when requested and {sandwich} is installed
#'
#' Three situations make a sandwich covariance wrong rather than merely
#' different, and each falls back to the model-based covariance with a note:
#' fitted values on the boundary of the parameter space (separation in a
#' binary model, an all-zero group in a count model), where the sandwich
#' collapses towards zero and reports astronomically small p-values; and an
#' observation with leverage 1 (a single-observation cell), whose residual is
#' zero, so HC0 and HC1 give its cell a zero standard error and HC2 to HC4
#' divide by zero. Frequency weights need a different meat, not a fallback:
#' the caller says when the weights are frequencies, and the sandwich is then
#' computed per observation (see \code{.freq_sandwich()}).
#'
#' @param model a fitted model.
#' @param vcov_type \code{"model"} or an HC type such as \code{"HC0"}.
#' @param freq_weights whether the prior weights count identical
#'   observations; the sandwich is then that of the expanded data.
#' @param welch_hint whether the small-sample note may point to
#'   \code{anova_welch()}. Only where it is a like-for-like alternative: it
#'   cannot adjust for covariates, so an ANCOVA passes \code{FALSE}.
#' @return list with \code{matrix} (or \code{NULL}) and \code{note}.
#' @noRd
.robust_vcov <- function(model, vcov_type = "model", freq_weights = FALSE,
                         welch_hint = TRUE) {
  if (identical(vcov_type, "model")) {
    return(list(matrix = NULL, note = character(0)))
  }
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    return(list(matrix = NULL, note = sprintf(
      "vcov_type = \"%s\" requested but the {sandwich} package is not installed; model-based standard errors were used instead.",
      vcov_type)))
  }
  if (inherits(model, "glm")) {
    fam <- tryCatch(stats::family(model)$family, error = function(e) "")
    mu <- stats::fitted(model)
    binary <- fam %in% c("binomial", "quasibinomial")
    count <- fam %in% c("poisson", "quasipoisson") || inherits(model, "negbin") ||
      grepl("^Negative Binomial", fam)
    # The same criterion as the separation note, so the two can never
    # disagree: a small separated group can stop well short of a fitted value
    # of 1e-8 while its coefficient has plainly diverged, and the sandwich
    # still collapses there. The fitted-value check catches what remains.
    at_boundary <- (binary || count) && (
      length(.check_separation(model)) > 0L ||
        (binary && any(mu < 1e-8 | mu > 1 - 1e-8)) ||
        (count && any(mu < 1e-8)))
    if (at_boundary) {
      return(list(matrix = NULL, note = sprintf(
        "Robust standard errors (%s) were not used: some fitted values are on the boundary (a group with no events, or all events), where the sandwich covariance collapses towards zero and reports spuriously small p-values. Model-based standard errors were used instead.",
        vcov_type)))
    }
  }
  # A row with leverage 1 is alone in its group or cell, so its residual is
  # zero by construction. Every HC type estimates that row's variance from its
  # residual: HC0 and HC1 give the cell a standard error of zero (an interval
  # of zero width), and HC2 to HC4 divide zero by zero.
  h <- tryCatch(stats::hatvalues(model), error = function(e) numeric(0))
  n_lev1 <- sum(h > 1 - 1e-8, na.rm = TRUE)
  if (n_lev1 > 0L) {
    return(list(matrix = NULL, note = sprintf(
      "Robust standard errors (%s) were not used: %d %s leverage 1 (the model fits %s exactly, as it does a group or cell with a single %s), so %s residual is zero by construction and the sandwich would give the parameters %s a standard error of zero (HC0, HC1) or none at all (HC2 to HC4). Model-based standard errors were used instead.",
      vcov_type, n_lev1, if (n_lev1 == 1L) "row has" else "rows have",
      if (n_lev1 == 1L) "it" else "them",
      if (freq_weights) "row" else "observation",
      if (n_lev1 == 1L) "its" else "their",
      if (n_lev1 == 1L) "it determines" else "they determine")))
  }
  got <- .collect_conditions(if (freq_weights) .freq_sandwich(model, vcov_type) else
    sandwich::vcovHC(model, type = vcov_type))
  V <- got$value
  if (inherits(V, "error")) {
    return(list(matrix = NULL, note = sprintf(
      "Robust covariance (%s) failed, model-based standard errors were used instead: %s",
      vcov_type, conditionMessage(V))))
  }
  if (!all(is.finite(V))) {
    return(list(matrix = NULL, note = sprintf(
      "Robust covariance (%s) could not be computed (it has non-finite entries); model-based standard errors were used instead.",
      vcov_type)))
  }
  notes <- .said_note(got$said, "sandwich::vcovHC()")
  w <- tryCatch(stats::weights(model, type = "prior"), error = function(e) NULL)
  if (is.null(w) && !is.null(model$prior.weights)) w <- model$prior.weights
  if (freq_weights) {
    notes <- c(notes, sprintf(
      "The robust covariance (%s) treats each of the %s observations the frequency weights represent as a unit, as it would on the data expanded to one row per observation; computed row by row it would count each row as one unit with an inflated score, and overstate the standard errors.",
      vcov_type, format(sum(w), big.mark = ",", decimal.mark = ".", scientific = FALSE)))
  } else if (!is.null(w) && any(w != 1)) {
    notes <- c(notes, "Robust standard errors treat each row as one independent unit, which is right for sampling or precision weights and for a row that is one binomial observation of several trials. If the weights instead count identical observations, expand the data to one row per observation first.")
  }
  if (!inherits(model, "glm") ||
      identical(tryCatch(stats::family(model)$family, error = function(e) ""), "gaussian")) {
    notes <- c(notes, paste0(
      "Comparisons that use robust standard errors keep the residual degrees of freedom of the model; with very small groups of unequal variance they can be anti-conservative",
      if (welch_hint) ", and for a one-way design anova_welch() is better calibrated." else "."))
  }
  list(matrix = V, note = notes)
}

#' Heteroscedasticity-consistent covariance under frequency weights
#'
#' A row with frequency weight w stands for w identical observations. Each of
#' them has the score u = r / w, where r is the row's score, and the leverage
#' h / w, where h is the row's hat value; the sandwich of the expanded data sums
#' w u^2 x x' (with the HC corrections on the per-observation leverage and the
#' observation count), where sandwich::vcovHC() would sum r^2 x x' = w^2 u^2 x x'
#' and so overstate the variance by a factor of about the typical weight. The
#' bread is the same either way, and the dispersion cancels as it does in
#' sandwich.
#' @param model a fitted \code{lm} or \code{glm} with whole-number prior weights.
#' @param type one of \code{"HC0"} to \code{"HC4"}.
#' @noRd
.freq_sandwich <- function(model, type) {
  X <- stats::model.matrix(model)
  keep <- !is.na(stats::coef(model))
  X <- X[, keep, drop = FALSE]
  if (inherits(model, "glm")) {
    w <- model$prior.weights
    ww <- stats::weights(model, type = "working")
    r <- as.vector(stats::residuals(model, type = "working")) * ww
  } else {
    w <- stats::weights(model)
    if (is.null(w)) w <- rep(1, nrow(X))
    ww <- w
    r <- as.vector(stats::residuals(model)) * w
  }
  cu <- solve(crossprod(X * sqrt(ww)))
  h <- rowSums((X %*% cu) * X) * ww / w
  u2 <- (r / w)^2
  n <- sum(w)
  k <- ncol(X)
  if (type %in% c("HC2", "HC3", "HC4") && any(h > 1 - sqrt(.Machine$double.eps))) {
    return(matrix(NA_real_, k, k, dimnames = list(colnames(X), colnames(X))))
  }
  omega <- switch(type,
    HC0 = u2,
    HC1 = u2 * n / (n - k),
    HC2 = u2 / (1 - h),
    HC3 = u2 / (1 - h)^2,
    HC4 = u2 / (1 - h)^pmin(4, n * h / k))
  V <- cu %*% crossprod(X * sqrt(w * omega)) %*% cu
  dimnames(V) <- list(colnames(X), colnames(X))
  V
}

#' Valid heteroscedasticity-consistent covariance types
#' @noRd
.vcov_choices <- function() c("model", "HC0", "HC1", "HC2", "HC3", "HC4")
