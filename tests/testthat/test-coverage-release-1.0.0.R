# Additional coverage for the 1.0.0 Bioconductor release.
# These tests exercise diagnostic printing, verbose orchestration helpers and
# validation/error paths that are not covered by the main test suite.

test_that("print.rank_assumptions reports GAM, GEE, LMM and FPCA diagnostics", {
  withr::local_seed(42)
  mat <- matrix(stats::rnorm(30 * 12), nrow = 30, ncol = 12)
  q_values <- seq(0.1, 1.2, length.out = 12)

  obj <- suppressWarnings(
    TSENAT:::.calculate_assumptions(mat, checks = "all", q_values = q_values)
  )
  checks <- attr(obj, "checks")
  expect_setequal(
    names(checks),
    c(
      "exchangeability", "monotonicity", "consistency", "gam_metrics",
      "gee_metrics", "lmm_metrics", "fpca_metrics"
    )
  )

  expect_no_error(
    suppressWarnings(
      suppressMessages(TSENAT:::print.rank_assumptions(obj))
    )
  )
})

test_that(".calculate_divergence validates its arguments", {
  expect_error(
    TSENAT:::.calculate_divergence(NULL, bootstrap = NA),
    "bootstrap must be a logical"
  )
  expect_error(
    TSENAT:::.calculate_divergence(NULL, paired = "yes"),
    "paired must be a logical"
  )
  expect_error(
    TSENAT:::.calculate_divergence(NULL, method = 1),
    "method must be a character string"
  )
  expect_error(
    TSENAT:::.calculate_divergence(NULL, nthreads = "many"),
    "nthreads must be a positive integer"
  )
  expect_error(
    TSENAT:::.calculate_divergence(NULL, progress = NA),
    "progress must be a logical"
  )
})

test_that("diversity helpers reject invalid input", {
  expect_error(
    TSENAT:::.calculate_tsallis_entropy(c(1, -1, 2)),
    "non-negative"
  )
  expect_error(
    TSENAT:::.normalize_zscore(1:5),
    "matrix or data.frame"
  )
  expect_error(
    TSENAT:::.calculate_tsallis_entropy(
      1:8,
      effective_length = c(1, 0, -1, -2, NA, Inf, NaN, 2)
    ),
    "invalid effective_length"
  )
})

test_that(".calculate_jeo validates its input", {
  expect_error(
    TSENAT:::.calculate_jeo(),
    "Either 'x' or both 'se' and 'res' must be provided"
  )
  expect_error(
    TSENAT:::.calculate_jeo(x = c("a", "b")),
    "must be numeric"
  )
  expect_error(
    TSENAT:::.calculate_jeo(x = c(1, NA, 2)),
    "missing values"
  )
  expect_error(
    TSENAT:::.calculate_jeo(x = c(-1, 2, 3)),
    "negative values"
  )
  expect_error(
    TSENAT:::.calculate_jeo(x = matrix(numeric(0), nrow = 0, ncol = 3)),
    "empty matrix"
  )
})

test_that(".test_q_condition_interaction validates required columns", {
  df <- data.frame(q = 1, condition = "A", entropy = 1)

  expect_error(
    TSENAT:::.test_q_condition_interaction(df, value_col = "missing"),
    "Column 'missing' not found"
  )
  expect_error(
    TSENAT:::.test_q_condition_interaction(df, q_col = "missing"),
    "Column 'missing' not found"
  )
  expect_error(
    TSENAT:::.test_q_condition_interaction(df, condition_col = "missing"),
    "Column 'missing' not found"
  )
})

test_that(".validate_pair_structure enforces the paired-design invariant", {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = matrix(1, nrow = 4, ncol = 4)),
    colData = S4Vectors::DataFrame(
      condition = c("control", "control", "treatment", "treatment"),
      row.names = c("s1", "s2", "s3", "s4")
    )
  )

  expect_true(TSENAT:::.validate_pair_structure(
    se,
    pair_ids = NULL,
    group_col = "condition",
    control_group = "control"
  ))
  expect_true(TSENAT:::.validate_pair_structure(
    se,
    pair_ids = c(s1 = "p1"),
    group_col = NULL,
    control_group = "control"
  ))

  bad_pair_ids <- c(s1 = "p1", s2 = NA_character_, s3 = "p1", s4 = "p1")
  expect_error(
    TSENAT:::.validate_pair_structure(
      se,
      pair_ids = bad_pair_ids,
      group_col = "condition",
      control_group = "control"
    ),
    "Paired-design invariant violated"
  )
})

test_that(".map_metadata_se requires an explicit condition column", {
  coldata <- data.frame(
    sample = c("s1", "s2"),
    condition = c("A", "B")
  )
  expect_error(
    TSENAT:::.map_metadata_se(NULL, coldata, condition_col = NULL),
    "condition_col"
  )
})

test_that("verbose orchestration helpers emit their summaries", {
  analysis <- suppressMessages(
    create_test_analysis(
      n_genes = 6,
      n_samples_per_group = 6,
      q_values = c(0.5, 1, 1.5)
    )
  )

  cfg <- TSENAT::TSENAT_config()
  cfg$paired <- TRUE
  cfg$bootstrap <- TRUE
  cfg$nboot <- 50
  cfg$bootstrap_method <- "percentile"
  cfg$bootstrap_ci <- 0.95
  cfg$pseudocount <- 0.5
  cfg$shrinkage <- "soft"
  cfg$norm <- FALSE

  expect_no_error(
    suppressMessages(
      TSENAT:::.log_pipeline_start(analysis@se, c(0.5, 1, 1.5), cfg)
    )
  )

  expect_no_error(
    suppressWarnings(
      suppressMessages(
        TSENAT:::.finalize_tsenat_analysis(
          analysis,
          verbose = TRUE,
          total_time = as.difftime(5, units = "secs"),
          step_times = list(
            a = as.difftime(2, units = "secs"),
            b = as.difftime(1, units = "secs"),
            c = as.difftime(1, units = "secs"),
            d = as.difftime(1, units = "secs")
          ),
          output_dir = tempdir(),
          tips = TRUE
        )
      )
    )
  )
})

test_that(".subset_analysis validates its input", {
  expect_error(
    TSENAT:::.subset_analysis(data.frame()),
    "TSENATAnalysis object"
  )

  analysis <- suppressMessages(
    create_test_analysis(
      n_genes = 4,
      n_samples_per_group = 4,
      q_values = c(0.5, 1)
    )
  )
  expect_error(
    TSENAT:::.subset_analysis(analysis, min_count = -1),
    "min_count must be >= 0"
  )
})

test_that(".prepare_paired_bootstrap_data warns on invalid pairing inputs", {
  x <- c(s1 = 1, s2 = 2)
  y <- c(s3 = 1, s4 = 2)

  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(x, y, pair_ids = c(1, 2)),
    "has no names"
  )

  factor_ids <- factor(c("a", "b"))
  names(factor_ids) <- c("s1", "s2")
  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(x, y, pair_ids = factor_ids),
    "must be a named"
  )

  pair_ids <- c(s1 = 1, s2 = 1, s3 = 2, s4 = 2)
  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(c(1, 2), y, pair_ids = pair_ids),
    "must have names"
  )

  empty_x <- setNames(numeric(0), character(0))
  empty_y <- setNames(numeric(0), character(0))
  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(empty_x, empty_y, pair_ids = pair_ids),
    "empty names"
  )

  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(
      c(s1 = 1, s9 = 2), c(s2 = 1),
      pair_ids = c(s1 = 1, s2 = 1)
    ),
    "Not all x samples"
  )
  expect_warning(
    TSENAT:::.prepare_paired_bootstrap_data(
      c(s1 = 1), c(s2 = 1, s9 = 2),
      pair_ids = c(s1 = 1, s2 = 1)
    ),
    "Not all y samples"
  )

  valid <- suppressWarnings(
    TSENAT:::.prepare_paired_bootstrap_data(
      c(s1 = 1, s2 = 2), c(s3 = 1, s4 = 2),
      pair_ids = c(s1 = 1, s2 = 1, s3 = 2, s4 = 2)
    )
  )
  expect_true(valid$valid)
})

test_that(".calculate_divergence_bootstrap falls back from BCa", {
  x <- c(10, 20, 30, 40)
  y <- c(12, 18, 33, 37)

  expect_warning(
    TSENAT:::.calculate_divergence_bootstrap(
      x, y,
      q = 1, nboot = 50, method = "bca"
    ),
    "BCa bootstrap not available"
  )

  bca_result <- suppressWarnings(
    TSENAT:::.calculate_divergence_bootstrap(
      x, y,
      q = 1, nboot = 50, method = "bca"
    )
  )
  expect_equal(bca_result$method, "percentile")

  no_boot <- TSENAT:::.calculate_divergence_bootstrap(x, y, q = 1, nboot = 0)
  expect_true(is.na(no_boot$lower_ci))
  expect_true(is.na(no_boot$upper_ci))
  expect_true(is.na(no_boot$method))
})

test_that(".tsallis_divergence_scalar handles edge cases", {
  d <- TSENAT:::.tsallis_divergence_scalar

  expect_true(is.na(d(numeric(0), c(1, 2))))
  expect_true(is.na(d(c(1, 2), c(1, 2, 3))))
  expect_true(is.na(d(c(0, 0), c(1, 2), q_val = 0)))
  expect_true(is.finite(d(c(10, 20), c(12, 18), q_val = 0)))
  expect_true(is.na(d(c(1, 2), c(3, 4), q_val = -1)))
})

test_that(".test_q_condition_interaction requires a subject column when paired", {
  df <- data.frame(q = 1, condition = "A", entropy = 1)
  expect_error(
    TSENAT:::.test_q_condition_interaction(
      df,
      paired = TRUE, subject_col = "subject"
    ),
    "Column 'subject' not found"
  )
})

test_that(".map_samples_to_group handles default and missing mappings", {
  expect_equal(
    TSENAT:::.map_samples_to_group(c("a", "b")),
    c(a = "Group", b = "Group")
  )

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = matrix(1, nrow = 2, ncol = 2,
      dimnames = list(c("t1", "t2"), c("s1", "s2")))),
    colData = S4Vectors::DataFrame(
      condition = c("A", "B"),
      row.names = c("s1", "s2")
    )
  )
  expect_error(
    TSENAT:::.map_samples_to_group(
      c("s1", "s9"),
      se = se, condition_col = "condition"
    ),
    "Missing sample_type mapping"
  )
})

test_that(".detect_pair_column errors when no candidate is present", {
  coldata <- S4Vectors::DataFrame(condition = c("A", "B"))
  expect_error(
    TSENAT:::.detect_pair_column(coldata, NULL),
    "Could not auto-detect pair column"
  )
})
