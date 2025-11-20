# Utility: generate ordered feature names with automatic zero-padding
generate_feature_names <- function(n, prefix = "Feature") {

  # compute digits required: e.g. 30 → 2 digits, 520 → 3 digits
  digits <- nchar(as.character(n))

  # build names with leading zeros
  sprintf(paste0(prefix, "%0", digits, "d"), 1:n)
}


#' Simulate Pre/Post Metabolomics Data with Correct Ordering and Group Effect
#'
#' @param n_subjects Number of subjects
#' @param n_features Number of metabolites
#' @param prop_treated Proportion in Intervention group
#' @param prop_affected Proportion of features affected by intervention
#' @param effect_size Effect added to Intervention subjects at T1
#' @param baseline_mean Baseline mean abundance
#' @param baseline_sd Baseline variation
#' @param noise_sd Measurement noise
#' @param seed Random seed
#' @param feature_prefix Prefix for feature names (default = "Feature")
#'
#' @return A list: expr, meta, affected_features
#' @export
simulate_metabolomics_prepost <- function(
    n_subjects    = 20,
    n_features    = 30,
    prop_treated  = 0.5,
    prop_affected = 0.25,
    effect_size   = 1.5,
    baseline_mean = 5,
    baseline_sd   = 1,
    noise_sd      = 0.3,
    seed          = 1,
    feature_prefix = "Feature"
){
  set.seed(seed)

  # ---- Utility: padded names ----
  generate_feature_names <- function(n, prefix = "Feature") {
    digits <- nchar(as.character(n))
    sprintf(paste0(prefix, "%0", digits, "d"), 1:n)
  }

  # ------------------------------------------------------
  # 1. Assign groups
  # ------------------------------------------------------
  n_treated <- round(n_subjects * prop_treated)
  group_vec <- c(rep("Control", n_subjects - n_treated),
                 rep("Intervention", n_treated))
  group_vec <- sample(group_vec, replace = FALSE)

  # ------------------------------------------------------
  # 2. Choose affected features
  # ------------------------------------------------------
  n_aff <- ceiling(n_features * prop_affected)
  affected_features <- sample(1:n_features, n_aff)

  # ------------------------------------------------------
  # 3. Generate baseline (T0)
  # ------------------------------------------------------
  T0 <- matrix(
    rnorm(n_features * n_subjects, mean = baseline_mean, sd = baseline_sd),
    nrow = n_features,
    ncol = n_subjects
  )

  # ------------------------------------------------------
  # 4. Generate T1 (noise)
  # ------------------------------------------------------
  T1 <- T0 + matrix(
    rnorm(n_features * n_subjects, mean = 0, sd = noise_sd),
    nrow = n_features
  )

  # ------------------------------------------------------
  # 5. Apply treatment effect for affected + intervention + T1
  # ------------------------------------------------------
  intervention_subjects <- which(group_vec == "Intervention")

  T1[affected_features, intervention_subjects] <-
    T1[affected_features, intervention_subjects] + effect_size

  # ------------------------------------------------------
  # 6. Build expr matrix with correct ordering
  # ------------------------------------------------------
  expr <- matrix(NA, nrow = n_features, ncol = 2 * n_subjects)

  colnames(expr) <- unlist(lapply(1:n_subjects, function(s)
    c(paste0("S", s, "_T0"), paste0("S", s, "_T1"))
  ))

  for (s in 1:n_subjects) {
    expr[, 2*s - 1] <- T0[, s]
    expr[, 2*s]     <- T1[, s]
  }

  # ---- NEW: padded feature names ----
  rownames(expr) <- generate_feature_names(n_features, feature_prefix)

  # ------------------------------------------------------
  # 7. Metadata table
  # ------------------------------------------------------
  meta <- data.frame(
    sample_id = colnames(expr),
    subject   = rep(1:n_subjects, each = 2),
    time      = rep(c("T0", "T1"), times = n_subjects),
    group     = rep(group_vec, each = 2),
    stringsAsFactors = FALSE
  )

  list(
    expr = expr,
    meta = meta,
    affected_features = affected_features
  )
}
