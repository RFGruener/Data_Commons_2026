validate_demeter2_matrix <- function(mat_demeter) {
  if (!is.matrix(mat_demeter) || !is.numeric(mat_demeter)) {
    stop("mat_demeter must be a numeric matrix.", call. = FALSE)
  }
  if (is.null(colnames(mat_demeter)) || any(colnames(mat_demeter) == "")) {
    stop("mat_demeter must have non-empty gene column names.", call. = FALSE)
  }
  if (anyDuplicated(colnames(mat_demeter)) > 0) {
    stop("mat_demeter contains duplicated gene column names.", call. = FALSE)
  }
  if (is.null(rownames(mat_demeter)) || any(rownames(mat_demeter) == "")) {
    stop("mat_demeter must have non-empty CCL_ID row names.", call. = FALSE)
  }

  invisible(TRUE)
}

validate_rnai_filter_thresholds <- function(thresholds) {
  is_number <- function(x) {
    is.numeric(x) && length(x) == 1 && !is.na(x)
  }

  required_thresholds <- c(
    "max_positive_fraction",
    "max_dependency_fraction_for_housekeeping",
    "min_CCL",
    "dependency_threshold",
    "min_CCL_with_dependency",
    "shrink_positive_values",
    "positive_transform_target_max"
  )
  missing_thresholds <- setdiff(required_thresholds, names(thresholds))

  if (length(missing_thresholds) > 0) {
    stop(
      "thresholds is missing required value(s): ",
      paste(missing_thresholds, collapse = ", "),
      call. = FALSE
    )
  }
  if (!is_number(thresholds$max_positive_fraction) ||
      thresholds$max_positive_fraction < 0 ||
      thresholds$max_positive_fraction > 1) {
    stop("max_positive_fraction must be a number between 0 and 1.", call. = FALSE)
  }
  if (!is_number(thresholds$max_dependency_fraction_for_housekeeping) ||
      thresholds$max_dependency_fraction_for_housekeeping < 0 ||
      thresholds$max_dependency_fraction_for_housekeeping > 1) {
    stop(
      "max_dependency_fraction_for_housekeeping must be a number between 0 and 1.",
      call. = FALSE
    )
  }
  if (!is_number(thresholds$min_CCL) || thresholds$min_CCL < 0) {
    stop("min_CCL must be a non-negative number.", call. = FALSE)
  }
  if (!is_number(thresholds$dependency_threshold)) {
    stop("dependency_threshold must be numeric.", call. = FALSE)
  }
  if (!is_number(thresholds$min_CCL_with_dependency) ||
      thresholds$min_CCL_with_dependency < 0) {
    stop("min_CCL_with_dependency must be a non-negative number.", call. = FALSE)
  }
  if (!is.logical(thresholds$shrink_positive_values) ||
      length(thresholds$shrink_positive_values) != 1 ||
      is.na(thresholds$shrink_positive_values)) {
    stop("shrink_positive_values must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_number(thresholds$positive_transform_target_max) ||
      thresholds$positive_transform_target_max <= 0) {
    stop("positive_transform_target_max must be a positive number.", call. = FALSE)
  }

  invisible(TRUE)
}

transform_positive_demeter2_values <- function(
    mat_demeter,
    positive_transform_target_max = 0.3,
    max_positive_value = NULL
) {
  validate_demeter2_matrix(mat_demeter)

  if (!is.numeric(positive_transform_target_max) ||
      length(positive_transform_target_max) != 1 ||
      is.na(positive_transform_target_max) ||
      positive_transform_target_max <= 0) {
    stop("positive_transform_target_max must be a positive number.", call. = FALSE)
  }
  if (!is.null(max_positive_value) &&
      (!is.numeric(max_positive_value) ||
       length(max_positive_value) != 1 ||
       is.na(max_positive_value) ||
       max_positive_value <= 0)) {
    stop("max_positive_value must be NULL or a positive number.", call. = FALSE)
  }

  transformed_demeter2 <- mat_demeter
  positive_values <- !is.na(transformed_demeter2) & transformed_demeter2 > 0

  if (!any(positive_values)) {
    return(transformed_demeter2)
  }

  if (is.null(max_positive_value)) {
    max_positive_value <- max(transformed_demeter2[positive_values], na.rm = TRUE)
  }

  scale_factor <- log1p(max_positive_value) / positive_transform_target_max

  transformed_demeter2[positive_values] <-
    log1p(transformed_demeter2[positive_values]) / scale_factor

  transformed_demeter2
}

filter_demeter2_by_audit <- function(
    mat_demeter,
    rnai_gene_audit,
    thresholds,
    require_FDA_target = FALSE,
    require_potential_target = FALSE,
    require_druggable_target = FALSE,
    force_include_genes = NULL,
    exclude_genes = NULL,
    shrink_positive_values = thresholds$shrink_positive_values
) {
  validate_demeter2_matrix(mat_demeter)
  validate_rnai_filter_thresholds(thresholds)

  required_audit_columns <- c(
    "gene",
    "n_CCL",
    "n_positive_values",
    "FDA_target",
    "potential_target",
    "druggable_target"
  )
  missing_audit_columns <- setdiff(required_audit_columns, names(rnai_gene_audit))

  if (length(missing_audit_columns) > 0) {
    stop(
      "rnai_gene_audit is missing required column(s): ",
      paste(missing_audit_columns, collapse = ", "),
      call. = FALSE
    )
  }
  if (anyDuplicated(rnai_gene_audit$gene) > 0) {
    stop("rnai_gene_audit contains duplicated gene values.", call. = FALSE)
  }

  audit <- rnai_gene_audit[match(colnames(mat_demeter), rnai_gene_audit$gene), ]
  if (any(is.na(audit$gene))) {
    stop("rnai_gene_audit does not contain every mat_demeter gene.", call. = FALSE)
  }

  n_values_lte_dependency_threshold <-
    colSums(mat_demeter <= thresholds$dependency_threshold, na.rm = TRUE)

  selected <- audit$n_positive_values <= audit$n_CCL * thresholds$max_positive_fraction &
    n_values_lte_dependency_threshold <
      audit$n_CCL * thresholds$max_dependency_fraction_for_housekeeping &
    audit$n_CCL >= thresholds$min_CCL &
    n_values_lte_dependency_threshold >= thresholds$min_CCL_with_dependency

  if (require_FDA_target) {
    selected <- selected & audit$FDA_target
  }
  if (require_potential_target) {
    selected <- selected & audit$potential_target
  }
  if (require_druggable_target) {
    selected <- selected & audit$druggable_target
  }

  if (!is.null(force_include_genes)) {
    selected <- selected | colnames(mat_demeter) %in% force_include_genes
  }
  if (!is.null(exclude_genes)) {
    selected <- selected & !colnames(mat_demeter) %in% exclude_genes
  }

  filtered_demeter2 <- mat_demeter[, selected, drop = FALSE]

  if (shrink_positive_values) {
    positive_values <- !is.na(mat_demeter) & mat_demeter > 0
    max_positive_value <- if (any(positive_values)) {
      max(mat_demeter[positive_values], na.rm = TRUE)
    } else {
      NULL
    }

    filtered_demeter2 <- transform_positive_demeter2_values(
      filtered_demeter2,
      positive_transform_target_max = thresholds$positive_transform_target_max,
      max_positive_value = max_positive_value
    )
  }

  filtered_demeter2
}
