#!/usr/bin/env Rscript

# Independent R reimplementation of every cell in build_journal_tables().
#
# R reads the Stata files, not the SAV files used by Python.  Selection rules
# are restated below rather than imported from Python.  Standard totals and
# ratios use survey::svrepdesign; cross-file products and within-file ratio
# contrasts use the same supplied replicate columns directly because those
# estimands are not expressible as a single ordinary survey design.

required <- c("haven", "survey")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop(
    "Missing R packages: ", paste(missing, collapse = ", "),
    ". Install with install.packages(c('haven','survey'))."
  )
}

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) != 1) stop("run this file with Rscript")
script_path <- normalizePath(sub("^--file=", "", file_arg))
naso_root <- dirname(dirname(script_path))
raw_dir <- file.path(naso_root, "data", "raw")
out_dir <- file.path(naso_root, "findings", "validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
r_path <- file.path(out_dir, "r-journal-estimates.csv")
comparison_path <- file.path(out_dir, "r-ci-comparison.csv")
report_path <- file.path(out_dir, "r-ci-validation.md")
r_temp_path <- paste0(r_path, ".tmp")
comparison_temp_path <- paste0(comparison_path, ".tmp")
report_temp_path <- paste0(report_path, ".tmp")
# A failed or interrupted run must not leave a stale PASS report or detailed
# comparison artifacts from an earlier run.
unlink(c(
  r_path, comparison_path, report_path,
  r_temp_path, comparison_temp_path, report_temp_path
))

N_REPS <- 100L
JK_SCALE <- (N_REPS - 1) / N_REPS
# Match the signed Python implementation's documented rounded t critical.
T_CRIT <- 1.9842
TOLERANCE <- 1e-8

rep_names <- function(prefix) paste0(prefix, seq_len(N_REPS))

as_plain <- function(data) {
  data[] <- lapply(data, function(x) {
    if (inherits(x, "haven_labelled")) as.numeric(x) else x
  })
  as.data.frame(data, check.names = FALSE)
}

read_pew <- function(filename, keep) {
  path <- file.path(raw_dir, filename)
  if (!file.exists(path)) stop("Missing registered, gitignored microdata: ", path)
  data <- haven::read_dta(path)
  absent <- setdiff(keep, names(data))
  if (length(absent) > 0) {
    stop(filename, " is missing required columns: ", paste(absent, collapse = ", "))
  }
  as_plain(data[keep])
}

ext_keep <- unique(c(
  "QKEY", "JPARENTS", "JEWISHCAT", "RELIGMOD", "RELCONSIDER_A",
  "AGE4CAT", "BELONG", "FUTUREJS_A",
  "PARTLESS_F", "PARTLESS_I", "ATTEND1", "MEMSYN1", "RITUAL",
  "EXTWEIGHT", rep_names("EXTWEIGHT")
))
scr_keep <- unique(c(
  "QKEY", "EXTCOMP", "RELIGMOD", "RELCONSIDER_A", "RELRAISED_A",
  "SCRWEIGHT", rep_names("SCRWEIGHT")
))
hh_keep <- unique(c(
  "RAISE", "JEWISHCAT", "HHWEIGHT", rep_names("HHWEIGHT")
))

ext <- read_pew("Jewish Americans in 2020 Extended Dataset.dta", ext_keep)
scr <- read_pew("Jewish Americans in 2020 Screening Dataset.dta", scr_keep)
hh <- read_pew("Jewish Americans in 2020 Household Dataset.dta", hh_keep)

if (nrow(ext) != 5881L || nrow(scr) != 68398L || nrow(hh) != 13526L) {
  stop("Pew row-count invariant failed")
}

audit_replicate_alignment <- function(scr, ext, cutoff = 1.5) {
  if (anyNA(scr$QKEY) || anyDuplicated(scr$QKEY) ||
      anyNA(ext$QKEY) || anyDuplicated(ext$QKEY)) {
    stop("R replicate audit requires nonmissing, unique QKEY values")
  }
  completed_keys <- scr$QKEY[scr$EXTCOMP %in% 1]
  if (!setequal(completed_keys, ext$QKEY) ||
      length(completed_keys) != nrow(ext)) {
    stop("R replicate audit found a Screening/Extended completer-key mismatch")
  }
  linked_index <- match(ext$QKEY, scr$QKEY)
  if (anyNA(linked_index) || any(!(scr$EXTCOMP[linked_index] %in% 1))) {
    stop("R replicate audit could not link every Extended completer")
  }
  linked_scr <- scr[linked_index, , drop = FALSE]
  scr_factor <- as.matrix(linked_scr[rep_names("SCRWEIGHT")]) /
    linked_scr$SCRWEIGHT
  ext_factor <- as.matrix(ext[rep_names("EXTWEIGHT")]) / ext$EXTWEIGHT
  ordinary <- scr_factor[scr_factor > 0 & scr_factor <= cutoff]
  doubled <- scr_factor[scr_factor > cutoff]
  if (length(ordinary) == 0L || length(doubled) == 0L ||
      !(max(ordinary) < cutoff && cutoff < min(doubled))) {
    stop("R replicate audit cutoff is not in a clean observed gap")
  }

  rows <- lapply(seq_len(N_REPS), function(i) {
    deleted_mask <- scr_factor[, i] == 0
    doubled_mask <- scr_factor[, i] > cutoff
    if (!any(deleted_mask) || !any(doubled_mask)) {
      stop("R replicate audit has an empty group for suffix ", i)
    }
    deleted_means <- colMeans(ext_factor[deleted_mask, , drop = FALSE])
    deleted_order <- order(deleted_means)
    deleted_best <- deleted_order[1]
    deleted_margin <- deleted_means[deleted_order[2]] -
      deleted_means[deleted_best]

    doubled_means <- colMeans(ext_factor[doubled_mask, , drop = FALSE])
    doubled_order <- order(doubled_means, decreasing = TRUE)
    doubled_best <- doubled_order[1]
    doubled_margin <- doubled_means[doubled_best] -
      doubled_means[doubled_order[2]]

    correlations <- vapply(seq_len(N_REPS), function(j) {
      stats::cor(scr_factor[, i], ext_factor[, j])
    }, numeric(1))
    correlation_order <- order(correlations, decreasing = TRUE)
    correlation_best <- correlation_order[1]
    correlation_margin <- correlations[correlation_best] -
      correlations[correlation_order[2]]
    passed <- deleted_best == i && doubled_best == i &&
      correlation_best == i && deleted_margin > 0 &&
      doubled_margin > 0 && correlation_margin > 0
    data.frame(
      replicate_index = i,
      deleted_best_suffix = deleted_best,
      deleted_margin = deleted_margin,
      doubled_best_suffix = doubled_best,
      doubled_margin = doubled_margin,
      correlation_best_suffix = correlation_best,
      same_suffix_correlation = correlations[i],
      correlation_margin = correlation_margin,
      pass = passed,
      check.names = FALSE
    )
  })
  do.call(rbind, rows)
}

alignment_r <- audit_replicate_alignment(scr, ext)
alignment_path <- file.path(out_dir, "replicate-index-alignment.csv")
if (!file.exists(alignment_path)) {
  stop(
    "Missing Python alignment artifact: run ",
    "validation/audit_replicate_alignment.py first"
  )
}
alignment_python <- read.csv(
  alignment_path, stringsAsFactors = FALSE, check.names = FALSE
)
if (!identical(names(alignment_python), names(alignment_r)) ||
    nrow(alignment_python) != N_REPS) {
  stop("Python/R replicate-alignment artifact shape differs")
}
alignment_integer_fields <- c(
  "replicate_index", "deleted_best_suffix", "doubled_best_suffix",
  "correlation_best_suffix"
)
if (!all(vapply(alignment_integer_fields, function(field) {
  identical(as.integer(alignment_python[[field]]), as.integer(alignment_r[[field]]))
}, logical(1)))) {
  stop("Python/R replicate-alignment suffix decisions differ")
}
alignment_numeric_fields <- c(
  "deleted_margin", "doubled_margin", "same_suffix_correlation",
  "correlation_margin"
)
alignment_max_diff <- max(vapply(alignment_numeric_fields, function(field) {
  max(abs(alignment_python[[field]] - alignment_r[[field]]))
}, numeric(1)))
alignment_python_pass <- tolower(as.character(alignment_python$pass)) == "true"
if (alignment_max_diff > TOLERANCE ||
    !all(alignment_python_pass) || !all(alignment_r$pass)) {
  stop("Python/R replicate-alignment scores failed")
}

make_design <- function(data, prefix) {
  design <- survey::svrepdesign(
    variables = data,
    repweights = as.matrix(data[rep_names(prefix)]),
    weights = data[[prefix]],
    type = "other",
    combined.weights = TRUE,
    scale = JK_SCALE,
    rscales = rep(1, N_REPS),
    mse = FALSE
  )
  if (survey::degf(design) != 99L) {
    stop("replicate design df is ", survey::degf(design), ", expected 99")
  }
  design
}

ext_design <- make_design(ext, "EXTWEIGHT")
scr_design <- make_design(scr, "SCRWEIGHT")
hh_design <- make_design(hh, "HHWEIGHT")

survey_total <- function(design, mask, scale = 1) {
  local <- design
  local$variables$.target <- as.numeric(mask)
  fit <- survey::svytotal(~.target, local)
  list(point = as.numeric(stats::coef(fit)) * scale,
       se = as.numeric(survey::SE(fit)) * scale)
}

survey_share <- function(design, numerator, denominator, scale = 1) {
  if (any(numerator & !denominator)) stop("numerator outside denominator")
  local <- design
  local$variables$.numerator <- as.numeric(numerator)
  local$variables$.denominator <- as.numeric(denominator)
  fit <- survey::svyratio(~.numerator, ~.denominator, local)
  list(point = as.numeric(stats::coef(fit)) * scale,
       se = as.numeric(survey::SE(fit)) * scale)
}

manual_jk <- function(point, replicates) {
  se <- sqrt(JK_SCALE * sum((replicates - mean(replicates))^2))
  list(point = point, se = se)
}

manual_difference <- function(data, first_numer, first_denom,
                              second_numer, second_denom, prefix,
                              scale = 100) {
  one <- function(w) {
    first <- sum(w[first_numer]) / sum(w[first_denom])
    second <- sum(w[second_numer]) / sum(w[second_denom])
    (first - second) * scale
  }
  point <- one(data[[prefix]])
  reps <- vapply(rep_names(prefix), function(column) one(data[[column]]), numeric(1))
  manual_jk(point, reps)
}

manual_product <- function(scr_mask, ext_numer, ext_denom, scale = 1) {
  one <- function(scr_w, ext_w) {
    sum(scr_w[scr_mask]) * sum(ext_w[ext_numer]) / sum(ext_w[ext_denom]) * scale
  }
  point <- one(scr$SCRWEIGHT, ext$EXTWEIGHT)
  reps <- vapply(seq_len(N_REPS), function(i) {
    one(scr[[paste0("SCRWEIGHT", i)]], ext[[paste0("EXTWEIGHT", i)]])
  }, numeric(1))
  manual_jk(point, reps)
}

independent_product <- function(scr_mask, ext_numer, ext_denom, scale = 1) {
  total <- survey_total(scr_design, scr_mask, scale)
  share <- survey_share(ext_design, ext_numer, ext_denom, 1)
  list(
    point = total$point * share$point,
    se = sqrt(share$point^2 * total$se^2 + total$point^2 * share$se^2)
  )
}

status_for <- function(n) {
  if (n < 30L) "suppressed" else if (n < 100L) "flag" else "ok"
}

result_rows <- list()

empty_result <- function(table_id, row, column, kind, status, unit) {
  data.frame(
    key = paste(table_id, row, column, sep = "::"),
    table_id = table_id,
    row = row,
    column = column,
    kind = kind,
    status = status,
    unit = unit,
    n_release = NA_real_,
    n_base = NA_real_,
    point = NA_real_,
    se = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_,
    bound_low = NA_real_,
    bound_high = NA_real_,
    statistic = NA_real_,
    numerator_df = NA_real_,
    denominator_df = NA_real_,
    p_value = NA_real_,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

add_estimate <- function(table_id, row, column, fit, unit, n_release, n_base) {
  status <- status_for(n_release)
  if (status == "suppressed") {
    # Never serialize the protected count or estimate.
    result_rows[[length(result_rows) + 1L]] <<-
      empty_result(table_id, row, column, "suppressed", status, unit)
    return(invisible(NULL))
  }
  result_rows[[length(result_rows) + 1L]] <<- data.frame(
    key = paste(table_id, row, column, sep = "::"),
    table_id = table_id,
    row = row,
    column = column,
    kind = "estimate",
    status = status,
    unit = unit,
    n_release = as.numeric(n_release),
    n_base = as.numeric(n_base),
    point = fit$point,
    se = fit$se,
    ci_low = fit$point - T_CRIT * fit$se,
    ci_high = fit$point + T_CRIT * fit$se,
    bound_low = NA_real_,
    bound_high = NA_real_,
    statistic = NA_real_,
    numerator_df = NA_real_,
    denominator_df = NA_real_,
    p_value = NA_real_,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

add_bound <- function(table_id, row, column, low, high, unit, n_release) {
  status <- status_for(n_release)
  if (status == "suppressed") {
    result_rows[[length(result_rows) + 1L]] <<-
      empty_result(table_id, row, column, "suppressed", status, unit)
    return(invisible(NULL))
  }
  result_rows[[length(result_rows) + 1L]] <<- data.frame(
    key = paste(table_id, row, column, sep = "::"),
    table_id = table_id,
    row = row,
    column = column,
    kind = "bound",
    status = status,
    unit = unit,
    n_release = as.numeric(n_release),
    n_base = as.numeric(n_release),
    point = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
    bound_low = low, bound_high = high,
    statistic = NA_real_, numerator_df = NA_real_,
    denominator_df = NA_real_, p_value = NA_real_,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

add_test <- function(table_id, row, column, test, unit, n_release, n_base) {
  status <- status_for(n_release)
  if (status == "suppressed") {
    result_rows[[length(result_rows) + 1L]] <<-
      empty_result(table_id, row, column, "suppressed", status, unit)
    return(invisible(NULL))
  }
  result_rows[[length(result_rows) + 1L]] <<- data.frame(
    key = paste(table_id, row, column, sep = "::"),
    table_id = table_id,
    row = row,
    column = column,
    kind = "test",
    status = status,
    unit = unit,
    n_release = as.numeric(n_release),
    n_base = as.numeric(n_base),
    point = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
    bound_low = NA_real_, bound_high = NA_real_,
    statistic = as.numeric(test$Ftest),
    numerator_df = as.numeric(test$df),
    denominator_df = as.numeric(test$ddf),
    p_value = as.numeric(test$p),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

suppress_count_partition_complement <- function(table_id, column) {
  indices <- which(vapply(result_rows, function(cell) {
    cell$table_id[[1]] == table_id && cell$column[[1]] == column
  }, logical(1)))
  hidden <- vapply(result_rows[indices], function(cell) {
    cell$status[[1]] %in% c("suppressed", "suppressed-complement")
  }, logical(1))
  if (sum(hidden) != 1L) return(invisible(NULL))

  candidates <- indices[!hidden]
  candidate_counts <- vapply(result_rows[candidates], function(cell) {
    cell$n_release[[1]]
  }, numeric(1))
  victim <- candidates[[which.min(candidate_counts)]]
  cell <- result_rows[[victim]]
  result_rows[[victim]] <<- empty_result(
    cell$table_id[[1]], cell$row[[1]], cell$column[[1]],
    "suppressed", "suppressed-complement", cell$unit[[1]]
  )
  invisible(NULL)
}

# -------------------------------------------------------------------------
# Independent classification axes
# -------------------------------------------------------------------------

parentage <- rep(NA_character_, nrow(ext))
parentage[ext$JPARENTS == 1] <- "Mother only"
parentage[ext$JPARENTS == 2] <- "Father only"
parentage[ext$JPARENTS == 3] <- "Both parents"
parentage[ext$JPARENTS == 11] <- "Remote family connection"
parentage[ext$JPARENTS %in% c(10, 50, 99)] <- "Unclear or other parentage"
parentage[ext$JPARENTS == 4] <- "Neither parent/no volunteered remote connection"
if (anyNA(parentage)) stop("R parentage classification is not exhaustive")
net_jewish <- ext$JEWISHCAT %in% c(1, 2)
# The questionnaire's internal JBR/JASIDE flags are not in the public file.
# Reconstruct affirmative current self-identification from the released final
# variables and Pew category definitions, independently of Python's helper.
self_identifies <- ext$JEWISHCAT %in% c(1, 2, 4) |
  (ext$JEWISHCAT %in% 3 &
     (ext$RELCONSIDER_A %in% 1 | ext$RELIGMOD %in% c(14, 15, 16)))
all_ext <- rep(TRUE, nrow(ext))

configs <- c(
  "Mother only", "Father only", "Both parents", "Remote family connection",
  "Unclear or other parentage",
  "Neither parent/no volunteered remote connection"
)

# parentage-population: 6 rows x 4 columns
for (config in configs) {
  denom <- parentage == config
  add_estimate(
    "parentage-population", config, "weighted population",
    survey_total(ext_design, denom, 1e-6), "M", sum(denom), sum(denom)
  )
  add_estimate(
    "parentage-population", config, "share of Extended universe",
    survey_share(ext_design, denom, all_ext, 100), "%", sum(denom), nrow(ext)
  )
  self_positive <- denom & self_identifies
  add_estimate(
    "parentage-population", config, "any current Jewish self-identification",
    survey_share(ext_design, self_positive, denom, 100), "%",
    sum(self_positive), sum(denom)
  )
  net_positive <- denom & net_jewish
  add_estimate(
    "parentage-population", config, "inside Pew net-Jewish categories",
    survey_share(ext_design, net_positive, denom, 100), "%",
    sum(net_positive), sum(denom)
  )
}
suppress_count_partition_complement(
  "parentage-population", "any current Jewish self-identification"
)
suppress_count_partition_complement(
  "parentage-population", "inside Pew net-Jewish categories"
)

age_rows <- list("All adults" = NULL, "18-29" = 1, "30-49" = 2,
                 "50-64" = 3, "65+" = 4)

# father-only-share-exactly-one-parent: 5 rows
for (label in names(age_rows)) {
  code <- age_rows[[label]]
  age_mask <- if (is.null(code)) all_ext else ext$AGE4CAT %in% code
  denom <- age_mask & parentage %in% c("Mother only", "Father only")
  positive <- denom & parentage == "Father only"
  add_estimate(
    "father-only-share-exactly-one-parent", label, "father only",
    survey_share(ext_design, positive, denom, 100), "%",
    sum(positive), sum(denom)
  )
}

# identification-by-parentage-and-age: 5 rows x 4 columns
shown <- c("Mother only", "Father only", "Both parents", "Remote family connection")
for (label in names(age_rows)) {
  code <- age_rows[[label]]
  age_mask <- if (is.null(code)) all_ext else ext$AGE4CAT %in% code
  for (config in shown) {
    denom <- age_mask & parentage == config
    positive <- denom & self_identifies
    add_estimate(
      "identification-by-parentage-and-age", label, config,
      survey_share(ext_design, positive, denom, 100), "%",
      sum(positive), sum(denom)
    )
  }
}

# net-jewish-by-parentage-and-age: 5 rows x 4 columns
for (label in names(age_rows)) {
  code <- age_rows[[label]]
  age_mask <- if (is.null(code)) all_ext else ext$AGE4CAT %in% code
  for (config in shown) {
    denom <- age_mask & parentage == config
    positive <- denom & net_jewish
    add_estimate(
      "net-jewish-by-parentage-and-age", label, config,
      survey_share(ext_design, positive, denom, 100), "%",
      sum(positive), sum(denom)
    )
  }
}

age_standardized_fit <- function(outcome) {
  base <- parentage %in% c("Mother only", "Father only") &
    ext$AGE4CAT %in% c(1, 2, 3, 4)
  age_values <- ext$AGE4CAT[base]
  group_values <- parentage[base]
  y <- as.numeric(outcome[base])
  one <- function(w) {
    weights <- w[base]
    age_distribution <- vapply(c(1, 2, 3, 4), function(code) {
      sum(weights[age_values == code]) / sum(weights)
    }, numeric(1))
    predictions <- vapply(c("Mother only", "Father only"), function(group) {
      rates <- vapply(c(1, 2, 3, 4), function(code) {
        cell <- group_values == group & age_values == code
        sum(weights[cell] * y[cell]) / sum(weights[cell])
      }, numeric(1))
      sum(age_distribution * rates)
    }, numeric(1))
    mother_prediction <- predictions[["Mother only"]]
    father_prediction <- predictions[["Father only"]]
    c(mother_prediction, father_prediction,
      father_prediction - mother_prediction)
  }
  point <- one(ext$EXTWEIGHT)
  reps <- vapply(rep_names("EXTWEIGHT"), function(column) {
    one(ext[[column]])
  }, numeric(3))
  fits <- lapply(seq_len(3), function(index) {
    manual_jk(point[index], reps[index, ])
  })
  group_bases <- c(
    sum(base & parentage == "Mother only"),
    sum(base & parentage == "Father only"),
    sum(base)
  )
  positives <- c(
    sum(base & parentage == "Mother only" & outcome),
    sum(base & parentage == "Father only" & outcome)
  )
  constituent_positives <- unlist(lapply(
    c("Mother only", "Father only"),
    function(group) vapply(c(1, 2, 3, 4), function(code) {
      sum(base & parentage == group & ext$AGE4CAT == code & outcome)
    }, numeric(1))
  ), use.names = FALSE)
  list(
    fits = fits, group_bases = group_bases, positives = positives,
    constituent_positives = constituent_positives
  )
}

# age-standardized-identity-by-parentage: 2 rows x 3 columns
standardized_specs <- list(
  "Any current Jewish self-identification" = self_identifies,
  "Inside Pew net-Jewish categories" = net_jewish
)
for (label in names(standardized_specs)) {
  result <- age_standardized_fit(standardized_specs[[label]])
  add_estimate(
    "age-standardized-identity-by-parentage", label,
    "mother only: standardized %",
    list(point = result$fits[[1]]$point * 100,
         se = result$fits[[1]]$se * 100),
    "%", min(result$constituent_positives[1:4]), result$group_bases[1]
  )
  add_estimate(
    "age-standardized-identity-by-parentage", label,
    "father only: standardized %",
    list(point = result$fits[[2]]$point * 100,
         se = result$fits[[2]]$se * 100),
    "%", min(result$constituent_positives[5:8]), result$group_bases[2]
  )
  add_estimate(
    "age-standardized-identity-by-parentage", label,
    "father only minus mother only",
    list(point = result$fits[[3]]$point * 100,
         se = result$fits[[3]]$se * 100),
    "pp", min(result$constituent_positives), result$group_bases[3]
  )
}

# age-specific-identity-contrasts: 4 rows x 2 columns
for (label in names(age_rows)[-1]) {
  code <- age_rows[[label]]
  father <- parentage == "Father only" & ext$AGE4CAT == code
  mother <- parentage == "Mother only" & ext$AGE4CAT == code
  for (outcome_label in names(standardized_specs)) {
    outcome <- standardized_specs[[outcome_label]]
    father_positive <- father & outcome
    mother_positive <- mother & outcome
    add_estimate(
      "age-specific-identity-contrasts", label, outcome_label,
      manual_difference(
        ext, father_positive, father, mother_positive, mother,
        "EXTWEIGHT", 100
      ),
      "pp", min(sum(father_positive), sum(mother_positive)),
      sum(father) + sum(mother)
    )
  }
}

# age-identity-interaction-tests: 2 rows x 1 column. survey::svyglm and
# regTermTest independently reproduce Python's replicate-covariance Wald test.
age_interaction_fit <- function(outcome) {
  base <- parentage %in% c("Mother only", "Father only") &
    ext$AGE4CAT %in% c(1, 2, 3, 4)
  local <- subset(ext_design, base)
  local$variables$.outcome <- as.numeric(outcome[base])
  local$variables$.father <- as.numeric(parentage[base] == "Father only")
  local$variables$.age <- factor(ext$AGE4CAT[base], levels = c(1, 2, 3, 4))
  fit <- survey::svyglm(.outcome ~ .father * .age, design = local)
  if (fit$df.residual != 92L) {
    stop("age interaction residual df is ", fit$df.residual, ", expected 92")
  }
  list(
    test = survey::regTermTest(fit, ~ .father:.age, method = "Wald"),
    base = base
  )
}
for (label in names(standardized_specs)) {
  outcome <- standardized_specs[[label]]
  result <- age_interaction_fit(outcome)
  positive_counts <- vapply(
    c("Mother only", "Father only"),
    function(group) vapply(c(1, 2, 3, 4), function(code) {
      sum(result$base & parentage == group & ext$AGE4CAT == code & outcome)
    }, numeric(1)),
    numeric(4)
  )
  add_test(
    "age-identity-interaction-tests", label,
    "design-based omnibus Wald test", result$test, "F",
    min(positive_counts), sum(result$base)
  )
}

# father-only-identity-decomposition: 5 rows x 2 columns
father_only <- parentage == "Father only"
outside_net <- father_only & !net_jewish
decomposition <- stats::setNames(
  list(
    father_only,
    outside_net,
    father_only & net_jewish,
    outside_net & self_identifies,
    outside_net & !self_identifies
  ),
  c(
    "All father-only respondents",
    "Outside Pew net-Jewish categories (subtotal)",
    "Inside Pew net-Jewish categories",
    "Outside net-Jewish categories but meets affirmative reconstruction",
    paste0(
      "Outside both the net-Jewish boundary and affirmative current ",
      "self-identification"
    )
  )
)
for (label in names(decomposition)) {
  mask <- decomposition[[label]]
  add_estimate(
    "father-only-identity-decomposition", label, "weighted population",
    survey_total(ext_design, mask, 1e-6), "M", sum(mask), sum(mask)
  )
  add_estimate(
    "father-only-identity-decomposition", label, "share of father-only group",
    survey_share(ext_design, mask, father_only, 100), "%",
    sum(mask), sum(father_only)
  )
}
suppress_count_partition_complement(
  "father-only-identity-decomposition", "share of father-only group"
)

# father-only-current-religion: 2 rows x 2 columns
headline_base <- outside_net & self_identifies
christian_linked_codes <- c(1, 2, 3, 4, 13, 14, 15, 22, 97)
religion_partition <- stats::setNames(
  list(
    headline_base & ext$RELIGMOD %in% christian_linked_codes,
    headline_base & !(ext$RELIGMOD %in% christian_linked_codes)
  ),
  c(
    "Explicitly Christian-linked present-religion code",
    "All other present-religion codes (exhaustive residual)"
  )
)
if (!all(Reduce(`|`, religion_partition) == headline_base) ||
    any(Reduce(`&`, religion_partition))) {
  stop("R current-religion branches do not partition headline base")
}
for (label in names(religion_partition)) {
  mask <- religion_partition[[label]]
  add_estimate(
    "father-only-current-religion", label, "weighted population",
    survey_total(ext_design, mask, 1e-6), "M", sum(mask), sum(mask)
  )
  add_estimate(
    "father-only-current-religion", label, "share of headline cell",
    survey_share(ext_design, mask, headline_base, 100), "%",
    sum(mask), sum(headline_base)
  )
}
suppress_count_partition_complement(
  "father-only-current-religion", "weighted population"
)
suppress_count_partition_complement(
  "father-only-current-religion", "share of headline cell"
)

item_masks <- function(base, valid, positive) {
  denom <- base & valid
  list(numer = denom & positive, denom = denom)
}

attachment_specs <- list(
  "belonging: at least some" = list(
    valid = ext$BELONG %in% c(1, 2, 3, 4),
    positive = ext$BELONG %in% c(1, 2)
  ),
  "importance that grandchildren be Jewish: at least somewhat" = list(
    valid = ext$FUTUREJS_A %in% c(1, 2, 3, 4),
    positive = ext$FUTUREJS_A %in% c(1, 2)
  ),
  "either exclusion reason" = list(
    valid = ext$PARTLESS_F %in% c(1, 2) & ext$PARTLESS_I %in% c(1, 2),
    positive = ext$PARTLESS_F %in% 1 | ext$PARTLESS_I %in% 1
  )
)

# attachment-exclusion-by-parentage: 3 rows x 3 columns
for (config in shown[1:3]) {
  base <- net_jewish & parentage == config
  for (column in names(attachment_specs)) {
    spec <- attachment_specs[[column]]
    masks <- item_masks(base, spec$valid, spec$positive)
    add_estimate(
      "attachment-exclusion-by-parentage", config, column,
      survey_share(ext_design, masks$numer, masks$denom, 100), "%",
      sum(masks$numer), sum(masks$denom)
    )
  }
}

# father-minus-mother-contrasts: 1 row x 5 columns
father_all <- parentage == "Father only"
mother_all <- parentage == "Mother only"
father_self <- father_all & self_identifies
mother_self <- mother_all & self_identifies
father_net <- father_all & net_jewish
mother_net <- mother_all & net_jewish
contrast_specs <- list(
  "any current Jewish self-identification" = list(
    first = list(numer = father_self, denom = father_all),
    second = list(numer = mother_self, denom = mother_all)
  ),
  "inside Pew net-Jewish categories" = list(
    first = list(numer = father_net, denom = father_all),
    second = list(numer = mother_net, denom = mother_all)
  )
)
for (column in names(attachment_specs)) {
  spec <- attachment_specs[[column]]
  contrast_specs[[column]] <- list(
    first = item_masks(father_net, spec$valid, spec$positive),
    second = item_masks(mother_net, spec$valid, spec$positive)
  )
}
contrast_columns <- c(
  "any current Jewish self-identification",
  "inside Pew net-Jewish categories",
  "belonging: at least some",
  "importance that grandchildren be Jewish: at least somewhat",
  "either exclusion reason"
)
for (column in contrast_columns) {
  spec <- contrast_specs[[column]]
  release_n <- min(sum(spec$first$numer), sum(spec$second$numer))
  base_n <- sum(spec$first$denom) + sum(spec$second$denom)
  add_estimate(
    "father-minus-mother-contrasts", "Father only minus mother only", column,
    manual_difference(
      ext, spec$first$numer, spec$first$denom,
      spec$second$numer, spec$second$denom, "EXTWEIGHT", 100
    ),
    "pp", release_n, base_n
  )
}

participation_specs <- list(
  "services at least a few times yearly" = list(
    valid = ext$ATTEND1 %in% c(1, 2, 3, 4, 5, 6),
    positive = ext$ATTEND1 %in% c(1, 2, 3, 4)
  ),
  "household congregation member" = list(
    valid = ext$MEMSYN1 %in% c(1, 2),
    positive = ext$MEMSYN1 %in% 1
  ),
  "Jewish life-cycle ritual in prior year" = list(
    valid = ext$RITUAL %in% c(1, 2),
    positive = ext$RITUAL %in% 1
  )
)

# participation-by-parentage: 3 rows x 3 columns
for (config in shown[1:3]) {
  base <- net_jewish & parentage == config
  for (column in names(participation_specs)) {
    spec <- participation_specs[[column]]
    masks <- item_masks(base, spec$valid, spec$positive)
    add_estimate(
      "participation-by-parentage", config, column,
      survey_share(ext_design, masks$numer, masks$denom, 100), "%",
      sum(masks$numer), sum(masks$denom)
    )
  }
}

# pn-sizing: 17 rows, including one non-CI bound and suppressed diagnostics
relig_not_jewish <- is.na(scr$RELIGMOD) | scr$RELIGMOD != 5
bgn <- relig_not_jewish & scr$RELCONSIDER_A %in% 2 & scr$RELRAISED_A %in% 1

if (anyNA(scr$QKEY) || anyDuplicated(scr$QKEY) ||
    anyNA(ext$QKEY) || anyDuplicated(ext$QKEY)) {
  stop("QKEY missing/duplicate invariant failed in R")
}
extended_keys <- ext$QKEY
completed_keys <- scr$QKEY[scr$EXTCOMP %in% 1]
if (!setequal(extended_keys, completed_keys) || length(completed_keys) != nrow(ext)) {
  stop("Screening EXTCOMP=1 and Extended QKEY invariant failed in R")
}
bgn_completed_keys <- scr$QKEY[bgn & scr$EXTCOMP %in% 1]
exact_denom <- ext$QKEY %in% bgn_completed_keys
exact_numer <- exact_denom & ext$JPARENTS %in% 2
if (any(exact_denom & !(ext$JEWISHCAT %in% 3))) {
  stop("linked exact-BG-N denominator is not nested in JEWISHCAT=3")
}

denom3 <- ext$JEWISHCAT %in% 3
numer3 <- denom3 & ext$JPARENTS %in% 2
denom34 <- ext$JEWISHCAT %in% c(3, 4)
numer34 <- denom34 & ext$JPARENTS %in% 2

bgn_fit <- survey_total(scr_design, bgn, 1e-6)
share3_fit_raw <- survey_share(ext_design, numer3, denom3, 1)
share3_fit_pct <- list(point = share3_fit_raw$point * 100,
                       se = share3_fit_raw$se * 100)
exact_share_fit <- survey_share(ext_design, exact_numer, exact_denom, 100)
share34_fit <- survey_share(ext_design, numer34, denom34, 100)

add_estimate(
  "pn-sizing", "BG-N pool (screener, SCRWEIGHT)", "estimate",
  bgn_fit, "M", sum(bgn), sum(bgn)
)
add_estimate(
  "pn-sizing", "Father-only share among all JEWISHCAT=3 (signed primary)",
  "estimate", share3_fit_pct, "%", sum(numer3), sum(denom3)
)
add_estimate(
  "pn-sizing",
  "Nonidentifying father-only population, signed primary (BG-N x JEWISHCAT=3 share)",
  "estimate", manual_product(bgn, numer3, denom3, 1e-6), "M",
  sum(numer3), sum(numer3)
)
add_estimate(
  "pn-sizing", "Post-review no-covariance diagnostic: signed primary product",
  "estimate", independent_product(bgn, numer3, denom3, 1e-6), "M",
  sum(numer3), sum(numer3)
)
add_estimate(
  "pn-sizing",
  "Post-registration sensitivity: father-only share among linked exact-BG-N completers",
  "estimate", exact_share_fit, "%", sum(exact_numer), sum(exact_denom)
)
add_estimate(
  "pn-sizing",
  "Post-registration sensitivity: population under linked exact-BG-N share",
  "estimate", manual_product(bgn, exact_numer, exact_denom, 1e-6), "M",
  sum(exact_numer), sum(exact_numer)
)
add_estimate(
  "pn-sizing",
  "Post-review no-covariance diagnostic: linked exact-BG-N product",
  "estimate", independent_product(bgn, exact_numer, exact_denom, 1e-6), "M",
  sum(exact_numer), sum(exact_numer)
)
add_estimate(
  "pn-sizing", "Sensitivity (i): share among JEWISHCAT in {3,4}", "estimate",
  share34_fit, "%", sum(numer34), sum(denom34)
)
add_estimate(
  "pn-sizing", "Sensitivity (i): population under that share", "estimate",
  manual_product(bgn, numer34, denom34, 1e-6), "M", sum(numer34), sum(numer34)
)
add_estimate(
  "pn-sizing",
  "Post-review no-covariance diagnostic: JEWISHCAT in {3,4} product",
  "estimate", independent_product(bgn, numer34, denom34, 1e-6), "M",
  sum(numer34), sum(numer34)
)

share3_ci <- c(
  share3_fit_raw$point - T_CRIT * share3_fit_raw$se,
  share3_fit_raw$point + T_CRIT * share3_fit_raw$se
)
pp10 <- share3_fit_raw$point + c(-0.10, 0.10)
share_bound <- if (diff(pp10) >= diff(share3_ci)) pp10 else share3_ci
share_bound <- pmax(0, pmin(1, share_bound))
add_bound(
  "pn-sizing", "Sensitivity (ii): population under prespecified share bound",
  "estimate", bgn_fit$point * share_bound[1], bgn_fit$point * share_bound[2],
  "M", sum(numer3)
)

father_only_completed_keys <- ext$QKEY[ext$JPARENTS %in% 2]
observed_father_only_bgn <-
  bgn & scr$EXTCOMP %in% 1 & scr$QKEY %in% father_only_completed_keys
bgn_noncompleter <- bgn & !(scr$EXTCOMP %in% 1)
selection_upper <- observed_father_only_bgn | bgn_noncompleter
add_estimate(
  "pn-sizing", "Post-registration worst-case noncompletion bound: lower endpoint",
  "estimate", survey_total(scr_design, observed_father_only_bgn, 1e-6), "M",
  sum(observed_father_only_bgn), sum(observed_father_only_bgn)
)
add_estimate(
  "pn-sizing", "Post-registration worst-case noncompletion bound: upper endpoint",
  "estimate", survey_total(scr_design, selection_upper, 1e-6), "M",
  sum(selection_upper), sum(selection_upper)
)

bgn_answered <- bgn & !is.na(scr$RELIGMOD) & !(scr$RELIGMOD %in% 99)
bgn_unanswered_n <- sum(bgn & !bgn_answered)
if (status_for(bgn_unanswered_n) == "suppressed") {
  result_rows[[length(result_rows) + 1L]] <- empty_result(
    "pn-sizing",
    "Post-registration diagnostic: BG-N pool excluding missing/not-answered RELIGMOD",
    "estimate", "suppressed", "suppressed-complement", "M"
  )
  result_rows[[length(result_rows) + 1L]] <- empty_result(
    "pn-sizing",
    "Post-registration diagnostic: primary population under that BG-N pool",
    "estimate", "suppressed", "suppressed-complement", "M"
  )
} else {
  add_estimate(
    "pn-sizing",
    "Post-registration diagnostic: BG-N pool excluding missing/not-answered RELIGMOD",
    "estimate", survey_total(scr_design, bgn_answered, 1e-6), "M",
    sum(bgn_answered), sum(bgn_answered)
  )
  add_estimate(
    "pn-sizing",
    "Post-registration diagnostic: primary population under that BG-N pool",
    "estimate", manual_product(bgn_answered, numer3, denom3, 1e-6), "M",
    sum(numer3), sum(numer3)
  )
}

tri <- hh$RAISE %in% 1 & hh$JEWISHCAT %in% 5
tri3 <- hh$RAISE %in% 1 & hh$JEWISHCAT %in% 3
add_estimate(
  "pn-sizing",
  "Sensitivity (iii): household triangulation (adults RAISE=1 & JEWISHCAT=5, HHWEIGHT)",
  "estimate", survey_total(hh_design, tri, 1e-6), "M", sum(tri), sum(tri)
)
add_estimate(
  "pn-sizing",
  "Sensitivity (iii) analogue — DEVIATION, not pre-registered (adults RAISE=1 & household JEWISHCAT=3, HHWEIGHT)",
  "estimate", survey_total(hh_design, tri3, 1e-6), "M", sum(tri3), sum(tri3)
)

r_results <- do.call(rbind, result_rows)
if (nrow(r_results) != 139L || anyDuplicated(r_results$key)) {
  stop("R journal surface expected 139 unique cells; got ", nrow(r_results))
}

python_path <- file.path(out_dir, "python-journal-estimates.csv")
if (!file.exists(python_path)) {
  stop("Missing Python reference: run validation/export_python_journal_estimates.py first")
}
python <- read.csv(
  python_path, stringsAsFactors = FALSE, check.names = FALSE,
  na.strings = c("")
)
if (!identical(python$key, r_results$key)) {
  missing_r <- setdiff(python$key, r_results$key)
  missing_python <- setdiff(r_results$key, python$key)
  stop(
    "Python/R cell keys or order differ. Missing in R: ",
    paste(missing_r, collapse = "; "), ". Missing in Python: ",
    paste(missing_python, collapse = "; ")
  )
}

# Fail closed on disclosure. If either implementation marks a row hidden,
# remove every count and numeric field from the R copy before comparison or
# serialization. This protects future complement-suppression disagreements as
# well as the current direct n < 30 rule.
hidden_statuses <- c("suppressed", "suppressed-complement")
hidden_by_either <- python$status %in% hidden_statuses |
  r_results$status %in% hidden_statuses
protected_fields <- c(
  "n_release", "n_base", "point", "se", "ci_low", "ci_high",
  "bound_low", "bound_high", "statistic", "numerator_df",
  "denominator_df", "p_value"
)
r_results[hidden_by_either, protected_fields] <- NA_real_

same_with_na <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
metadata_fields <- c("kind", "status", "unit", "n_release", "n_base")
metadata_ok <- vapply(metadata_fields, function(field) {
  same_with_na(python[[field]], r_results[[field]])
}, logical(1))

numeric_fields <- c(
  "point", "se", "ci_low", "ci_high", "bound_low", "bound_high",
  "statistic", "numerator_df", "denominator_df", "p_value"
)
max_diffs <- setNames(numeric(length(numeric_fields)), numeric_fields)
numeric_ok <- setNames(logical(length(numeric_fields)), numeric_fields)
for (field in numeric_fields) {
  paired <- !is.na(python[[field]]) & !is.na(r_results[[field]])
  missing_mismatch <- xor(is.na(python[[field]]), is.na(r_results[[field]]))
  diffs <- abs(python[[field]][paired] - r_results[[field]][paired])
  max_diffs[field] <- if (length(diffs) == 0) 0 else max(diffs)
  numeric_ok[field] <- !any(missing_mismatch) && max_diffs[field] <= TOLERANCE
}

comparison <- data.frame(
  key = r_results$key,
  kind = r_results$kind,
  status = r_results$status,
  n_release_python = python$n_release,
  n_release_r = r_results$n_release,
  n_base_python = python$n_base,
  n_base_r = r_results$n_base,
  point_python = python$point,
  point_r = r_results$point,
  point_abs_diff = abs(python$point - r_results$point),
  se_python = python$se,
  se_r = r_results$se,
  se_abs_diff = abs(python$se - r_results$se),
  ci_low_python = python$ci_low,
  ci_low_r = r_results$ci_low,
  ci_low_abs_diff = abs(python$ci_low - r_results$ci_low),
  ci_high_python = python$ci_high,
  ci_high_r = r_results$ci_high,
  ci_high_abs_diff = abs(python$ci_high - r_results$ci_high),
  bound_low_python = python$bound_low,
  bound_low_r = r_results$bound_low,
  bound_high_python = python$bound_high,
  bound_high_r = r_results$bound_high,
  statistic_python = python$statistic,
  statistic_r = r_results$statistic,
  statistic_abs_diff = abs(python$statistic - r_results$statistic),
  numerator_df_python = python$numerator_df,
  numerator_df_r = r_results$numerator_df,
  denominator_df_python = python$denominator_df,
  denominator_df_r = r_results$denominator_df,
  p_value_python = python$p_value,
  p_value_r = r_results$p_value,
  p_value_abs_diff = abs(python$p_value - r_results$p_value),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

pass <- all(metadata_ok) && all(numeric_ok)
report <- c(
  "# Independent R validation of journal confidence intervals",
  "",
  paste0("**Result: ", if (pass) "PASS" else "FAIL", "**"),
  "",
  paste0("Validated ", nrow(r_results), " journal-table cells: ",
         sum(r_results$kind == "estimate"), " released interval estimates, ",
         sum(r_results$kind == "test"), " released design-based tests, ",
         sum(r_results$kind == "bound"), " released non-CI bound, and ",
         sum(r_results$kind == "suppressed"),
         " suppressed cells checked structurally without exporting their counts or estimates."),
  "",
  "## Independent implementation",
  "",
  paste0("- R ", getRversion(), "; survey ", packageVersion("survey"),
         "; haven ", packageVersion("haven"), "."),
  "- R read Pew's Stata `.dta` files; the Python production path reads the independently shipped `.sav` files.",
  "- Standard totals and ratios used `survey::svrepdesign(type = \"other\")` with the 100 supplied replicate weights, combined weights, scale 99/100, replicate scales 1, and `mse = FALSE` (replicate-mean centering).",
  "- Cross-file products paired SCRWEIGHTi with EXTWEIGHTi by replicate index. A linked-record deletion/doubling/correlation audit independently confirmed the same suffix ordering for all 100 replicates; the Python/R alignment-score maximum difference was below 1e-8.",
  "- Three no-covariance product diagnostics used the first-order independent delta variance; they are sensitivity analyses, not conservative bounds.",
  "- Saturated age margins recomputed all eight parentage-by-age rates and the pooled age distribution under every supplied replicate. Age-specific contrasts were paired by replicate.",
  "- Omnibus interactions used survey::svyglm followed by survey::regTermTest(method = \"Wald\"); their 92 denominator df equal 99 design df minus seven non-intercept model df.",
  "- Two-sided intervals use 99 design degrees of freedom and the production implementation's rounded critical value 1.9842.",
  "- R restates all selection rules directly; the Python export supplies only final comparison values, never masks or replicate estimates.",
  "",
  "## Maximum absolute Python-R differences",
  "",
  "| Field | Maximum absolute difference | Pass at 1e-8 |",
  "|---|---:|:---:|",
  vapply(numeric_fields, function(field) {
    paste0("| ", field, " | ", format(max_diffs[field], scientific = TRUE, digits = 6),
           " | ", if (numeric_ok[field]) "yes" else "no", " |")
  }, character(1)),
  "",
  paste0("Metadata agreement (kind, release status, unit, released n/base): ",
         if (all(metadata_ok)) "exact" else "FAILED", "."),
  "",
  "## Scope",
  "",
  "Pew describes grouped JK2 with case doubling. A conventional scale-1 normalization would increase the production standard errors by sqrt(100/99), approximately 0.5%. The analysis retains the public codebook's executable Stata specification and disclosed 99/100 operational multiplier.",
  "",
  "This is an independent software/file-format reproduction of the signed variance implementation. It does not create an external benchmark for Pew's unpublished margins of error or adjudicate that small normalization ambiguity.",
  "",
  "Full released-cell comparisons are in `r-ci-comparison.csv`. Suppressed rows contain no protected counts, estimates, intervals, or test statistics."
)

if (!pass) {
  # Do not leave stale or partially validated detailed artifacts behind.
  unlink(c(r_path, comparison_path))
  writeLines(report, report_path)
  cat("FAIL - detailed R/comparison CSVs withheld; see", report_path, "\n")
  quit(status = 1)
}

write.csv(r_results, r_temp_path, row.names = FALSE, na = "")
write.csv(comparison, comparison_temp_path, row.names = FALSE, na = "")
if (!file.rename(r_temp_path, r_path)) {
  unlink(r_temp_path)
  stop("could not publish ", r_path)
}
if (!file.rename(comparison_temp_path, comparison_path)) {
  unlink(c(r_path, comparison_temp_path))
  stop("could not publish ", comparison_path)
}
writeLines(report, report_temp_path)
if (!file.rename(report_temp_path, report_path)) {
  unlink(c(r_path, comparison_path, report_temp_path))
  stop("could not publish ", report_path)
}

cat(if (pass) "PASS" else "FAIL", "-", nrow(r_results), "cells; max SE diff",
    format(max_diffs["se"], scientific = TRUE), "\n")
cat("wrote", r_path, "\n")
cat("wrote", comparison_path, "\n")
cat("wrote", report_path, "\n")
