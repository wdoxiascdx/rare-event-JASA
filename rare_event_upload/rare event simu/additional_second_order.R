additional_config <- list(
  n_shape = 10000L, n1_shape = c(50L, 100L, 150L, 200L),
  n_sparse = c(2000L, 3000L, 5000L), n1_sparse = c(20L, 30L, 50L, 100L),
  second_s_fixed = c(5, 10, 15), s_multiplier = 2,
  p_shape = 50L, active_shape = 20L,
  skew_log_variance = 2,
  kurtosis_log_sd = 1.5,
  mixture_mean = 1, mixture_variance = 2,
  p_sparse = 500L, active_sparse = 10L, sparse_shift = 0.45, sparse_rho = 0.2,
  T_sim = 1000L, num_cores = 18L, progress_batch = 180L, block_size = 512L,
  n_calibration = 1000L, T_calibration = 80L,
  seed = 20261130L,
  run_families = c("shape", "sparse"),
  output_dir = "additional_second_order_n10000_p50_and_sparse_results"
)

ex_set_seed <- function(seed) assign(".Random.seed", seed, envir = .GlobalEnv)

ex_group_seeds <- function(seed, count) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed); state <- .Random.seed
  out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- state; state <- parallel::nextRNGStream(state)
  }
  out
}

ex_tasks <- function(group_seed, count, stride = 3L) {

  state <- group_seed; out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- list(replication = i, seed = state)
    for (j in seq_len(stride)) state <- parallel::nextRNGSubStream(state)
  }
  out
}

ex_progress <- function(label, done, total, elapsed, added) {
  filled <- floor(26 * done / total)
  eta <- if (done == total) "0.0" else if (added > 0L) {
    sprintf("%.1f", elapsed / added * (total - done) / 60)
  } else "--"
  cat(sprintf("\r%s [%s%s] %5.1f%% | %d/%d replications complete, %d left, ETA %s min    ",
              label, strrep("=", filled), strrep(" ", 26 - filled),
              100 * done / total, done, total, total - done, eta))
  flush.console()
}

ex_batches <- function(cl, tasks, fun, args, file, label, batch_size) {
  if (!file.exists(file) && file.exists(paste0(file, ".bak"))) {
    if (!file.rename(paste0(file, ".bak"), file)) stop("Could not restore checkpoint ", file)
  }
  state <- if (file.exists(file)) readRDS(file) else {
    list(done = 0L, chunks = list(), wall_sec = 0)
  }
  total <- length(tasks); initial <- state$done; elapsed <- 0
  if (initial > total) stop("The number of saved replications exceeds T_sim. Restore T_sim or use a new output directory.")
  ex_progress(label, initial, total, 0, 0)
  if (initial < total) for (start in seq.int(initial + 1L, total, by = batch_size)) {
    ids <- seq.int(start, min(start + batch_size - 1L, total))
    tick <- proc.time()[["elapsed"]]
    ans <- do.call(parallel::parLapplyLB,
                  c(list(cl = cl, X = tasks[ids], fun = fun, chunk.size = 1L), args))
    used <- proc.time()[["elapsed"]] - tick
    elapsed <- elapsed + used
    state$wall_sec <- state$wall_sec + used
    state$chunks[[length(state$chunks) + 1L]] <- do.call(rbind, ans)
    state$done <- max(ids)

    tmp <- paste0(file, ".tmp"); bak <- paste0(file, ".bak")
    saveRDS(state, tmp, compress = FALSE)
    if (file.exists(bak)) unlink(bak)
    if (file.exists(file) && !file.rename(file, bak)) stop("Could not update checkpoint ", file)
    if (!file.rename(tmp, file)) {
      if (file.exists(bak)) file.rename(bak, file)
      stop("Could not save checkpoint ", file)
    }
    if (file.exists(bak)) unlink(bak)
    ex_progress(label, state$done, total, elapsed, state$done - initial)
  }
  cat("\n")
  list(raw = do.call(rbind, state$chunks), wall_sec = state$wall_sec)
}

ex_generate_X <- function(n, p, rho) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  if (p > 1L) for (j in 2:p) {
    X[, j] <- rho * X[, j - 1L] + sqrt(1 - rho^2) * X[, j]
  }
  X
}

ex_distances <- function(X, Y) {
  xx <- rowSums(X^2); yy <- rowSums(Y^2); xy <- tcrossprod(X, Y)
  cosine <- (1 + xy) / outer(sqrt(1 + xx), sqrt(1 + yy))
  list(dcov = sqrt(pmax(outer(xx, yy, "+") - 2 * xy, 0)),
       IPcov = acos(pmin(pmax(cosine, -1), 1)))
}

ex_within <- function(X, block_size, keep = NULL, details = FALSE) {
  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- selected <- square <- setNames(numeric(2L), metrics)
  rows <- if (details) matrix(0, n, 2L, dimnames = list(NULL, metrics)) else NULL
  if (n < 2L) return(list(total = total, selected = selected, square = square, rows = rows))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- ex_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
      same <- ii == jj; weight <- if (same) 1 else 2
      for (metric in metrics) {
        D <- distances[[metric]]
        if (same) diag(D) <- 0
        total[metric] <- total[metric] + weight * sum(D)
        if (!is.null(keep)) {
          selected[metric] <- selected[metric] + weight * sum(D[keep[i], keep[j], drop = FALSE])
        }
        if (details) {
          square[metric] <- square[metric] + weight * sum(D^2)
          rows[i, metric] <- rows[i, metric] + rowSums(D)
          if (!same) rows[j, metric] <- rows[j, metric] + colSums(D)
        }
      }
    }
  }
  list(total = total, selected = selected, square = square, rows = rows)
}

ex_Uxx <- function(M, n) {
  (M$square - 2 * colSums(M$rows^2) / (n - 2) +
     M$total^2 / ((n - 1) * (n - 2))) / (n * (n - 3))
}

ex_bit_settings <- function(n, n1, cfg) {
  s <- c(cfg$second_s_fixed, cfg$s_multiplier * log(n))
  method <- c(paste0("BIT_s", cfg$second_s_fixed), "BIT_2logn")
  target <- s * n1
  if (any(!is.finite(s) | s < 1 | target <= 1 | target >= n - n1) ||
      anyDuplicated(method)) stop("Second-order BIT requires s >= 1 and 1 < s*n1 < n-n1.")
  data.frame(method = method, s = s, n0_target = target,
             inclusion_probability = target / (n - n1))
}

ex_within_many <- function(X, block_size, keep) {

  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- setNames(numeric(2L), metrics)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), metrics))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- ex_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
      same <- ii == jj; weight <- if (same) 1 else 2
      for (metric in metrics) {
        D <- distances[[metric]]
        if (same) diag(D) <- 0
        total[metric] <- total[metric] + weight * sum(D)
        for (k in seq_len(ncol(keep))) {
          selected[k, metric] <- selected[k, metric] +
            weight * sum(D[keep[i, k], keep[j, k], drop = FALSE])
        }
      }
    }
  }
  list(total = total, selected = selected)
}

ex_cross_many <- function(X0, X1, keep, block_size) {
  total <- c(dcov = 0, IPcov = 0)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), names(total)))
  for (i0 in seq.int(1L, nrow(X0), by = block_size)) {
    i <- seq.int(i0, min(nrow(X0), i0 + block_size - 1L))
    for (j0 in seq.int(1L, nrow(X1), by = block_size)) {
      j <- seq.int(j0, min(nrow(X1), j0 + block_size - 1L))
      distances <- ex_distances(X0[i, , drop = FALSE], X1[j, , drop = FALSE])
      for (metric in names(total)) {
        D <- distances[[metric]]
        total[metric] <- total[metric] + sum(D)
        for (k in seq_len(ncol(keep))) {
          selected[k, metric] <- selected[k, metric] + sum(D[keep[i, k], , drop = FALSE])
        }
      }
    }
  }
  list(total = total, selected = selected)
}

# Compute the dcov and IPcov statistics.
ex_second_stat <- function(case_sum, control_sum, cross_sum, a, m, target) {
  if (m < 2L) return(c(dcov = 0, IPcov = 0))
  (4 * (m - 1) * (a - 1) * cross_sum - 2 * a * (a - 1) * control_sum -
     2 * m * (m - 1) * case_sum) / (a * (a - 1) * target * (target - 1))
}

ex_second_variance <- function(a, b, target, xi02) {

  q <- target / b
  B2 <- b * (b - 1) * q^2
  B3 <- B2 * (b - 2) * q; B4 <- B3 * (b - 3) * q
  (2 * xi02 * a / (a - 1) * (B4 + 4 * B3 + 2 * B2) +
     4 * xi02 * a * (B3 + B2) + 2 * xi02 * a^2 * B2) /
    (target^2 * (target - 1)^2)
}

ex_RB_rows <- function(T_value, variance, setting, method, m, target, sigma2 = NA_real_) {
  if (any(!is.finite(T_value)) || any(!is.finite(variance) | variance <= 0))
    stop("The test statistic is nonfinite or the null variance is invalid. The replication stopped without recording a decision.")
  first <- setting$order == "first"
  scaled <- if (first) sqrt(setting$n1) * T_value else setting$n1 * T_value
  Z <- scaled / sqrt(variance)
  data.frame(method = method, statistic = names(T_value),
             estimate = unname(T_value), scaled_statistic = unname(scaled),
             variance = unname(variance), Z = unname(Z),
             p_value = if (first) 2 * pnorm(-abs(Z)) else pnorm(Z, lower.tail = FALSE),
             critical_05 = qnorm(if (first) 0.975 else 0.95),
             critical_01 = qnorm(if (first) 0.995 else 0.99),
             calibration = if (first) "normal_two_sided" else "normal_upper_independent_xi",
             Uxy = NA_real_, Uxx = NA_real_, Uyy = NA_real_, sigma2 = sigma2,
             s = if (method == "BIT") setting$s else NA_real_,
             n0_target = target, n0_used = m,
             inclusion_probability = target / (setting$n - setting$n1))
}

ex_merge_rows <- function(previous, current, keys) {
  if (is.null(previous) || !nrow(previous)) return(current)
  old_key <- do.call(paste, c(previous[keys], sep = "|"))
  new_key <- do.call(paste, c(current[keys], sep = "|"))
  previous <- previous[!old_key %in% new_key, , drop = FALSE]
  columns <- union(names(current), names(previous))
  for (key in setdiff(columns, names(previous))) previous[[key]] <- rep(NA, nrow(previous))
  for (key in setdiff(columns, names(current))) current[[key]] <- rep(NA, nrow(current))
  rbind(previous[, columns, drop = FALSE], current[, columns, drop = FALSE])
}

ex_settings <- function(cfg) {
  shape <- expand.grid(n = cfg$n_shape, n1 = cfg$n1_shape,
                       stringsAsFactors = FALSE)
  shape$family <- "shape"

  shape$setting_id <- 100L + seq_len(nrow(shape))
  sparse <- expand.grid(n = cfg$n_sparse, n1 = cfg$n1_sparse,
                        stringsAsFactors = FALSE)
  sparse$family <- "sparse"
  sparse$setting_id <- 12L + seq_len(nrow(sparse))
  z <- rbind(shape, sparse)
  if (anyDuplicated(z[, c("family", "n", "n1")]) || anyDuplicated(z$setting_id))
    stop("Duplicate sample size setting or random stream ID.")
  z$p <- ifelse(z$family == "shape", cfg$p_shape, cfg$p_sparse)
  z$rho <- ifelse(z$family == "shape", 0, cfg$sparse_rho)
  z$feature_scale <- 1
  z$noise_feature_scale <- 1
  z$order <- "second"
  z
}

# Estimate the variance components for both tests.
ex_xi_once <- function(task, cfg, family) {
  ex_set_seed(task$seed)
  p <- if (family == "shape") cfg$p_shape else cfg$p_sparse
  rho <- if (family == "shape") 0 else cfg$sparse_rho
  X <- ex_generate_X(cfg$n_calibration, p, rho)
  xi <- 4 * ex_Uxx(ex_within(X, cfg$block_size, details = TRUE), nrow(X))
  data.frame(replication = task$replication, dcov = unname(xi[1]), IPcov = unname(xi[2]))
}

# Generate case features for the selected scenario.
ex_cases <- function(base_cases, scenario, cfg) {
  X <- base_cases; a <- nrow(X)
  if (scenario == "skewness") {
    W <- exp(sqrt(cfg$skew_log_variance) *
               base_cases[, seq_len(cfg$active_shape), drop = FALSE])
    X[, seq_len(cfg$active_shape)] <-
      (W - exp(cfg$skew_log_variance / 2)) /
      sqrt(exp(2 * cfg$skew_log_variance) - exp(cfg$skew_log_variance))
  } else if (scenario == "kurtosis") {
    sign <- matrix(ifelse(runif(a * cfg$active_shape) < 0.5, -1, 1), nrow = a)
    X[, seq_len(cfg$active_shape)] <-
      sign * exp(cfg$kurtosis_log_sd *
                   base_cases[, seq_len(cfg$active_shape), drop = FALSE] -
                   cfg$kurtosis_log_sd^2)
  } else if (scenario == "multimodal") {
    sign <- ifelse(runif(a) < 0.5, -1, 1)
    X[, seq_len(cfg$active_shape)] <-
      sweep(sqrt(cfg$mixture_variance) *
              base_cases[, seq_len(cfg$active_shape), drop = FALSE],
            1L, cfg$mixture_mean * sign, "+") /
      sqrt(cfg$mixture_variance + cfg$mixture_mean^2)
  } else if (scenario == "sparse") {
    X[, seq_len(cfg$active_sparse)] <-
      X[, seq_len(cfg$active_sparse), drop = FALSE] + cfg$sparse_shift
  } else if (scenario != "null") stop("Unknown simulation scenario.")
  X
}

# Compare RIT and BIT within one replication.
ex_once <- function(task, setting, cfg, xi02) {
  ex_set_seed(task$seed)
  a <- setting$n1; b <- setting$n - a
  X0 <- ex_generate_X(b, setting$p, setting$rho)
  base_cases <- ex_generate_X(a, setting$p, setting$rho)
  rules <- ex_bit_settings(setting$n, a, cfg)
  keep <- outer(runif(b), rules$inclusion_probability, "<")
  colnames(keep) <- rules$method
  controls <- ex_within_many(X0, cfg$block_size, keep)
  scenarios <- if (setting$family == "shape") c("null", "skewness", "kurtosis", "multimodal") else c("null", "sparse")
  records <- list()
  for (scenario in scenarios) {
    X1 <- ex_cases(base_cases, scenario, cfg)
    cases <- ex_within(X1, cfg$block_size)$total
    cross <- ex_cross_many(X0, X1, keep, cfg$block_size)
    record <- ex_RB_rows(ex_second_stat(cases, controls$total, cross$total, a, b, b),
                         ex_second_variance(a, b, b, xi02), setting, "RIT", b, b)
    for (k in seq_len(nrow(rules))) {
      m <- sum(keep[, k]); target <- rules$n0_target[k]
      local_setting <- setting; local_setting$s <- rules$s[k]
      ans <- ex_RB_rows(ex_second_stat(cases, controls$selected[k, ], cross$selected[k, ], a, m, target),
                        ex_second_variance(a, b, target, xi02), local_setting, "BIT", m, target)
      ans$method <- rules$method[k]
      record <- rbind(record, ans)
    }
    record$n <- setting$n; record$n1 <- a; record$p <- setting$p; record$rho <- setting$rho
    record$family <- setting$family; record$scenario <- scenario
    record$feature_scale <- 1
    record$noise_feature_scale <- 1
    record$replication <- task$replication
    record$reject_05 <- record$p_value < 0.05
    records[[length(records) + 1L]] <- record
  }
  do.call(rbind, records)
}

# Summarize rejection rates by scenario and method.
ex_summary <- function(raw) {
  groups <- split(raw, interaction(raw$scenario, raw$statistic, raw$method, drop = TRUE))
  out <- lapply(groups, function(z) {
    ans <- z[1, c("family", "n", "n1", "p", "rho", "scenario", "statistic", "method", "s", "n0_target", "feature_scale", "noise_feature_scale")]
    ans$type <- if (ans$scenario == "null") "size" else "power"
    ans$n_rep <- nrow(z); ans$n_reject <- sum(z$reject_05)
    ans$rate_05 <- mean(z$reject_05)
    ans$MCSE <- sqrt(ans$rate_05 * (1 - ans$rate_05) / ans$n_rep)
    ans$mean_n0_used <- mean(z$n0_used)
    ans
  })
  result <- do.call(rbind, out); rownames(result) <- NULL; result
}

ex_tables <- function(summary, cfg) {
  methods <- c("RIT", paste0("BIT_s", cfg$second_s_fixed), "BIT_2logn")
  for (family in unique(summary$family)) for (scenario in unique(summary$scenario)) {
    for (metric in c("dcov", "IPcov")) {
      z <- summary[summary$family == family & summary$scenario == scenario & summary$statistic == metric, ]
      if (!nrow(z)) next
      tab <- unique(z[, c("n", "n1")]); tab <- tab[order(tab$n1, tab$n), ]
      for (method in methods) tab[[method]] <- vapply(seq_len(nrow(tab)), function(i) {
        value <- z$rate_05[z$n == tab$n[i] & z$n1 == tab$n1[i] & z$method == method]
        if (length(value) != 1L) stop("A method is missing or duplicated in the summary.")
        value
      }, numeric(1))
      write.csv(tab, file.path(cfg$output_dir, paste0("table_", family, "_", scenario, "_", metric, "_05.csv")), row.names = FALSE)
    }
  }
}

# Compare RIT and BIT under changes in distribution shape and sparse signals.
run_additional <- function(cfg = additional_config) {
  sample_sizes <- c(cfg$n_shape, cfg$n1_shape, cfg$n_sparse, cfg$n1_sparse)
  stopifnot(cfg$T_sim >= 2L, cfg$T_calibration >= 2L, cfg$n_calibration >= 4L,
            cfg$num_cores >= 1L, cfg$block_size >= 1L, cfg$progress_batch >= 1L,
            length(cfg$n_shape) > 0L, length(cfg$n1_shape) > 0L,
            length(cfg$n_sparse) > 0L, length(cfg$n1_sparse) > 0L,
            all(is.finite(sample_sizes)), all(sample_sizes == floor(sample_sizes)),
            all(c(cfg$n1_shape, cfg$n1_sparse) >= 2L),
            cfg$p_shape >= cfg$active_shape, cfg$active_shape >= 1L,
            cfg$p_sparse >= cfg$active_sparse, cfg$active_sparse >= 1L,
            abs(cfg$sparse_rho) < 1, cfg$skew_log_variance > 0,
            cfg$kurtosis_log_sd > 0,
            cfg$mixture_mean > 0, cfg$mixture_variance > 0,
            all(cfg$run_families %in% c("shape", "sparse")))
  settings <- ex_settings(cfg)
  bit_rules <- do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
    z <- settings[i, ]
    rules <- ex_bit_settings(z$n, z$n1, cfg)
    data.frame(family = rep(z$family, nrow(rules)), n = rep(z$n, nrow(rules)),
               n1 = rep(z$n1, nrow(rules)), rules, row.names = NULL)
  }))
  selected <- settings[settings$family %in% cfg$run_families, ]
  if (!nrow(selected)) stop("No settings selected.")
  for (sub in c("", "checkpoints", "replications"))
    dir.create(file.path(cfg$output_dir, sub), recursive = TRUE, showWarnings = FALSE)
  env <- environment(run_additional)
  fun_names <- c("ex_set_seed", "ex_group_seeds", "ex_tasks", "ex_progress", "ex_batches",
                 "ex_generate_X", "ex_distances", "ex_within", "ex_Uxx", "ex_bit_settings",
                 "ex_within_many", "ex_cross_many", "ex_second_stat", "ex_second_variance",
                 "ex_RB_rows", "ex_merge_rows", "ex_settings", "ex_xi_once", "ex_cases",
                 "ex_once", "ex_summary", "ex_tables")
  signature <- list(config = cfg[setdiff(names(cfg), c("T_sim", "num_cores", "progress_batch", "output_dir", "run_families"))],
                    functions = lapply(mget(fun_names, env), function(f) list(formals(f), body(f))))
  manifest_file <- file.path(cfg$output_dir, "run_manifest.rds")
  if (file.exists(manifest_file) && !identical(readRDS(manifest_file)$signature, signature))
    stop("This directory contains results from different settings or functions. Choose a new output_dir.")
  roots <- ex_group_seeds(cfg$seed, max(settings$setting_id) + 2L)
  saveRDS(list(config = cfg, settings = settings, roots = roots, signature = signature,
               session = sessionInfo()), manifest_file)
  write.csv(settings, file.path(cfg$output_dir, "settings.csv"), row.names = FALSE)
  write.csv(bit_rules, file.path(cfg$output_dir, "bit_settings.csv"), row.names = FALSE)
  capture.output(dput(cfg), file = file.path(cfg$output_dir, "config_used.txt"))
  capture.output(sessionInfo(), file = file.path(cfg$output_dir, "sessionInfo.txt"))
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
  cat(sprintf("Using %d R workers and %d replications per setting. Each kernel (dcov and IPcov) is evaluated with RIT and four BIT settings.\n",
              cfg$num_cores, cfg$T_sim))
  cat("Selected simulation families include ", paste(cfg$run_families, collapse = ", "),
      ". BIT uses s = 5, 10, 15, 2*log(n).\n", sep = "")
  cl <- parallel::makePSOCKcluster(cfg$num_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, fun_names, envir = env)
  invisible(parallel::clusterEvalQ(cl, {
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
      RhpcBLASctl::blas_set_num_threads(1L); RhpcBLASctl::omp_set_num_threads(1L)
    }
    NULL
  }))
  summary_file <- file.path(cfg$output_dir, "summary.csv")
  timing_file <- file.path(cfg$output_dir, "timing.csv")
  summary <- if (file.exists(summary_file)) read.csv(summary_file) else NULL
  timing <- if (file.exists(timing_file)) read.csv(timing_file) else NULL
  xi02 <- list(); xi_rows <- list()
  for (family in unique(selected$family)) {
    group <- match(family, c("shape", "sparse"))
    cal <- ex_batches(cl, ex_tasks(roots[[group]], cfg$T_calibration, stride = 1L),
                      ex_xi_once, list(cfg = cfg, family = family),
                      file.path(cfg$output_dir, "checkpoints", paste0("xi_", family, ".rds")),
                      paste0("xi ", family), cfg$progress_batch)
    xi02[[family]] <- colMeans(cal$raw[, c("dcov", "IPcov")])
    if (any(!is.finite(xi02[[family]]) | xi02[[family]] <= 0)) stop("The calibrated xi must be finite and positive.")
    xi_rows[[family]] <- data.frame(family = family, statistic = names(xi02[[family]]),
                                    n_calibration = cfg$n_calibration, T_calibration = cfg$T_calibration,
                                    xi02 = unname(xi02[[family]]),
                                    MCSE = apply(cal$raw[, c("dcov", "IPcov")], 2, sd) / sqrt(cfg$T_calibration))
    write.csv(cal$raw, file.path(cfg$output_dir, paste0("xi_", family, "_replications.csv")), row.names = FALSE)
    timing <- ex_merge_rows(timing, data.frame(task = paste0("xi_", family), n_rep = cfg$T_calibration,
                                              wall_sec = cal$wall_sec), "task")
  }
  xi_file <- file.path(cfg$output_dir, "xi_calibration.csv")
  xi_previous <- if (file.exists(xi_file)) read.csv(xi_file) else NULL
  xi_table <- ex_merge_rows(xi_previous, do.call(rbind, xi_rows), "family")
  write.csv(xi_table, xi_file, row.names = FALSE)
  for (j in seq_len(nrow(selected))) {
    setting <- selected[j, ]; key <- sprintf("%s_n%d_n1_%d", setting$family, setting$n, setting$n1)
    cat(sprintf("\nSetting %d/%d (%s, p=%d). RIT and the four BIT settings share the same data and distances.\n",
                j, nrow(selected), key, setting$p))
    ans <- ex_batches(cl, ex_tasks(roots[[setting$setting_id + 2L]], cfg$T_sim, stride = 1L),
                      ex_once, list(setting = setting, cfg = cfg, xi02 = xi02[[setting$family]]),
                      file.path(cfg$output_dir, "checkpoints", paste0(key, ".rds")), key, cfg$progress_batch)
    write.csv(ans$raw, file.path(cfg$output_dir, "replications", paste0(key, ".csv")), row.names = FALSE)
    current <- ex_summary(ans$raw)
    summary <- ex_merge_rows(summary, current, c("family", "n", "n1"))
    timing <- ex_merge_rows(timing, data.frame(task = key, n_rep = cfg$T_sim, wall_sec = ans$wall_sec), "task")
    write.csv(summary, summary_file, row.names = FALSE)
    write.csv(timing, timing_file, row.names = FALSE)
    ex_tables(summary, cfg)
    print(current[, c("scenario", "statistic", "method", "n_rep", "type", "rate_05", "MCSE")], row.names = FALSE)
  }
  cat("\nDone. Results saved in ", normalizePath(cfg$output_dir, winslash = "/"), "\n", sep = "")
  invisible(list(summary = summary, timing = timing, xi = xi_rows))
}

if (!isTRUE(getOption("additional.functions_only", FALSE))) {
  additional_results <- run_additional(additional_config)
}
