study1_config <- list(
  T_sim = 5000L, num_cores = 18L, progress_batch = 180L,
  study1_first_n = c(100L, 1000L, 5000L, 10000L, 20000L),
  study1_first_fixed_n1 = 50L, study1_first_fixed_n = 20000L,
  study1_first_n1 = c(50L, 100L, 200L, 500L),
  study1_second_n = c(200L, 500L, 1000L, 2000L, 5000L),
  study1_second_fixed_n1 = 50L, study1_second_fixed_n = 5000L,
  study1_second_n1 = c(20L, 30L, 50L, 100L),
  first_mean_shift = 0.20, first_logistic_beta = 0.20,
  p = 50L, rho = 0.2, active_p = 10L,
  second_mean_shift = 0.25, second_logistic_beta = 0.2,
  block_size = 512L, seed = 20261126L,
  run_orders = c("first", "second"),
  output_dir = "study1_5000_results"
)

s1_settings <- function(cfg) {
  out <- list()
  for (ord in c("first", "second")) {
    prefix <- paste0("study1_", ord, "_")
    g <- unique(rbind(
      data.frame(n = cfg[[paste0(prefix, "n")]],
                 n1 = cfg[[paste0(prefix, "fixed_n1")]]),
      data.frame(n = cfg[[paste0(prefix, "fixed_n")]],
                 n1 = cfg[[paste0(prefix, "n1")]])))
    g$study <- 1L; g$order <- ord
    g$p <- if (ord == "first") 1L else cfg$p
    g$rho <- if (ord == "first") 0 else cfg$rho
    g$mean_shift <- cfg[[paste0(ord, "_mean_shift")]]
    g$logistic_beta <- cfg[[paste0(ord, "_logistic_beta")]]
    g$s <- NA_real_
    g$bit_n0_target <- g$s * g$n1
    g$bit_probability <- g$bit_n0_target / (g$n - g$n1)
    out[[length(out) + 1L]] <- g
  }
  out <- do.call(rbind, out); rownames(out) <- NULL
  out$setting_id <- seq_len(nrow(out))
  out
}

s1_set_seed <- function(seed) assign(".Random.seed", seed, envir = .GlobalEnv)

s1_group_seeds <- function(seed, count) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed); state <- .Random.seed
  out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- state; state <- parallel::nextRNGStream(state)
  }
  out
}

s1_tasks <- function(group_seed, count, stride = 3L) {

  state <- group_seed; out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- list(replication = i, seed = state)
    for (j in seq_len(stride)) state <- parallel::nextRNGSubStream(state)
  }
  out
}

s1_progress <- function(label, done, total, elapsed, added) {
  filled <- floor(26 * done / total)
  eta <- if (done == total) "0.0" else if (added > 0L) {
    sprintf("%.1f", elapsed / added * (total - done) / 60)
  } else "--"
  cat(sprintf("\r%s [%s%s] %5.1f%% | %d/%d replications complete, %d left, ETA %s min    ",
              label, strrep("=", filled), strrep(" ", 26 - filled),
              100 * done / total, done, total, total - done, eta))
  flush.console()
}

s1_batches <- function(cl, tasks, fun, args, file, label, batch_size) {
  if (!file.exists(file) && file.exists(paste0(file, ".bak"))) {
    if (!file.rename(paste0(file, ".bak"), file)) stop("Could not restore checkpoint ", file)
  }
  state <- if (file.exists(file)) readRDS(file) else {
    list(done = 0L, chunks = list(), wall_sec = 0)
  }
  total <- length(tasks); initial <- state$done; elapsed <- 0
  if (initial > total) stop("The number of saved replications exceeds T_sim. Restore T_sim or use a new output directory.")
  s1_progress(label, initial, total, 0, 0)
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
    s1_progress(label, state$done, total, elapsed, state$done - initial)
  }
  cat("\n")
  list(raw = do.call(rbind, state$chunks), wall_sec = state$wall_sec)
}

s1_adjust_labels <- function(Y, n1) {
  difference <- sum(Y) - n1
  if (difference > 0L) {
    idx <- which(Y == 1L)
    Y[idx[sample.int(length(idx), difference)]] <- 0L
  } else if (difference < 0L) {
    idx <- which(Y == 0L)
    Y[idx[sample.int(length(idx), -difference)]] <- 1L
  }
  Y
}

s1_generate_X <- function(n, p, rho) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  if (p > 1L) for (j in 2:p) {
    X[, j] <- rho * X[, j - 1L] + sqrt(1 - rho^2) * X[, j]
  }
  X
}

# Generate a sample with the specified number of cases.
s1_generate <- function(setting, scenario, cfg) {
  n <- setting$n; n1 <- setting$n1; n0 <- n - n1
  first <- setting$order == "first"
  prefix <- ""
  ord <- if (first) "first" else "second"
  mean_shift <- cfg[[paste0(prefix, ord, "_mean_shift")]]
  logistic_beta <- cfg[[paste0(prefix, ord, "_logistic_beta")]]
  X <- if (first) rnorm(n) else s1_generate_X(n, cfg$p, cfg$rho)
  Y <- c(rep.int(1L, n1), rep.int(0L, n0))
  raw_n1 <- n1; flips <- 0L
  if (scenario == "example1") {
    if (first) X[Y == 1L] <- X[Y == 1L] + mean_shift else {
      X[Y == 1L, seq_len(cfg$active_p)] <-
        X[Y == 1L, seq_len(cfg$active_p), drop = FALSE] + mean_shift
    }
  } else if (scenario == "example2") {
    signal <- if (first) logistic_beta * X else {
      logistic_beta * rowSums(X[, seq_len(cfg$active_p), drop = FALSE])
    }
    Y <- rbinom(n, 1L, plogis(log(n1 / n0) + signal))
    raw_n1 <- sum(Y); flips <- abs(raw_n1 - n1)
    Y <- s1_adjust_labels(Y, n1)
  }
  list(X = X, Y = Y, raw_n1 = raw_n1, labels_flipped = flips)
}

s1_distances <- function(X, Y) {
  xx <- rowSums(X^2); yy <- rowSums(Y^2); xy <- tcrossprod(X, Y)
  cosine <- (1 + xy) / outer(sqrt(1 + xx), sqrt(1 + yy))
  list(dcov = sqrt(pmax(outer(xx, yy, "+") - 2 * xy, 0)),
       IPcov = acos(pmin(pmax(cosine, -1), 1)))
}

s1_within <- function(X, block_size, keep = NULL, details = FALSE) {
  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- selected <- square <- setNames(numeric(2L), metrics)
  rows <- if (details) matrix(0, n, 2L, dimnames = list(NULL, metrics)) else NULL
  if (n < 2L) return(list(total = total, selected = selected, square = square, rows = rows))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- s1_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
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

s1_Uxx <- function(M, n) {
  (M$square - 2 * colSums(M$rows^2) / (n - 2) +
     M$total^2 / ((n - 1) * (n - 2))) / (n * (n - 3))
}

# Test for association using Pearson and Kendall correlations.
s1_classical_first <- function(data) {
  X <- data$X; Y <- data$Y; n <- length(X); a <- sum(Y); b <- n - a
  r <- cor(X, Y)
  t_value <- r * sqrt((n - 2) / max(1 - r^2, .Machine$double.eps))
  ranks <- rank(X, ties.method = "average")
  S <- 2 * sum(ranks[Y == 1L]) - a * (n + 1)
  variance_S <- 4 * a * b * sum((ranks - (n + 1) / 2)^2) / (n * (n - 1))
  tie_sizes <- if (anyDuplicated(X)) rle(sort(X))$lengths else 1L
  pairs_X <- n * (n - 1) / 2 - sum(tie_sizes * (tie_sizes - 1) / 2)
  tau <- S / sqrt(pairs_X * a * b)
  z <- c(Pearson = t_value, Kendall = S / sqrt(variance_S))
  data.frame(method = "Classical", statistic = names(z),
             estimate = c(r, tau), scaled_statistic = c(t_value, S),
             variance = c(NA_real_, variance_S), Z = unname(z),
             p_value = c(2 * pt(-abs(t_value), df = n - 2), 2 * pnorm(-abs(z[2]))),
             critical_05 = c(qt(0.975, n - 2), qnorm(0.975)),
             critical_01 = c(qt(0.995, n - 2), qnorm(0.995)),
             calibration = c("Student_t_two_sided", "normal_two_sided_tie_corrected"),
             Uxy = NA_real_, Uxx = NA_real_, Uyy = NA_real_, sigma2 = var(X),
             s = NA_real_, n0_target = b, n0_used = b, inclusion_probability = 1)
}

# Test for association using distance and improved projection correlations.
s1_classical_second <- function(data, cfg) {
  X <- data$X; Y <- data$Y; n <- nrow(X); a <- sum(Y); b <- n - a
  M <- s1_within(X, cfg$block_size, keep = Y == 1L, details = TRUE)

  cross_sum <- colSums(M$rows[Y == 1L, , drop = FALSE]) - M$selected
  rows_B <- ifelse(Y == 1L, b, a)
  Uxy <- (2 * cross_sum - 2 * colSums(M$rows * rows_B) / (n - 2) +
            M$total * (2 * a * b) / ((n - 1) * (n - 2))) / (n * (n - 3))
  Uxx <- s1_Uxx(M, n)
  Uyy <- rep(4 * a * b * (a - 1) * (b - 1) /
               (n * (n - 1) * (n - 2) * (n - 3)), 2L)

  label_scale <- c(1, pi / 4)
  Uxy <- Uxy * label_scale; Uyy <- Uyy * label_scale^2
  if (any(Uxx <= 0) || any(Uyy <= 0)) stop("The squared norm of a U-centered distance matrix must be positive. Check the data.")
  corr_U <- Uxy / sqrt(Uxx * Uyy)
  Z <- sqrt(n * (n - 1) / 2) * corr_U
  data.frame(method = "Classical", statistic = c("dcor", "IPcor"),
             estimate = unname(corr_U), scaled_statistic = unname(Uxy),
             variance = unname(2 * Uxx * Uyy / (n * (n - 1))), Z = unname(Z),
             p_value = pnorm(Z, lower.tail = FALSE),
             critical_05 = qnorm(0.95), critical_01 = qnorm(0.99),
             calibration = "U_centered_high_dimensional_normal_upper",
             Uxy = unname(Uxy), Uxx = unname(Uxx), Uyy = unname(Uyy), sigma2 = NA_real_,
             s = NA_real_, n0_target = b, n0_used = b, inclusion_probability = 1)
}

# Evaluate the classical tests under the null and both alternatives.
s1_once <- function(task, setting, cfg) {
  state <- task$seed; out <- vector("list", 3L)
  scenarios <- c("null", "example1", "example2")
  for (j in seq_along(scenarios)) {
    s1_set_seed(state)
    data <- s1_generate(setting, scenarios[j], cfg)
    ans <- if (setting$order == "first") s1_classical_first(data) else s1_classical_second(data, cfg)
    ans$study <- setting$study; ans$order <- setting$order
    ans$n <- setting$n; ans$n1 <- setting$n1; ans$p <- setting$p; ans$rho <- setting$rho
    ans$mean_shift <- setting$mean_shift; ans$logistic_beta <- setting$logistic_beta
    ans$replication <- task$replication; ans$scenario <- scenarios[j]
    ans$reject_05 <- ans$p_value < 0.05; ans$reject_01 <- ans$p_value < 0.01
    ans$raw_n1 <- data$raw_n1; ans$labels_flipped <- data$labels_flipped
    ans$worker_pid <- Sys.getpid()
    out[[j]] <- ans
    state <- parallel::nextRNGSubStream(state)
  }
  do.call(rbind, out)
}

s1_summary <- function(raw) {
  groups <- split(raw, interaction(raw$method, raw$statistic, drop = TRUE))
  out <- lapply(groups, function(d) {
    H0 <- d[d$scenario == "null", ]; H1 <- d[d$scenario == "example1", ]
    H2 <- d[d$scenario == "example2", ]
    ans <- d[1, c("study", "order", "n", "n1", "p", "rho", "method", "statistic",
                   "mean_shift", "logistic_beta", "s", "n0_target", "inclusion_probability", "calibration")]
    ans$n_rep <- nrow(H0)
    vals <- c(size_05 = mean(H0$reject_05), size_01 = mean(H0$reject_01),
              power_theory_example1_05 = mean(H1$reject_05),
              power_theory_example2_05 = mean(H2$reject_05),
              power_theory_example1_01 = mean(H1$reject_01),
              power_theory_example2_01 = mean(H2$reject_01))
    counts <- c(nrow(H0), nrow(H0), nrow(H1), nrow(H2), nrow(H1), nrow(H2))
    names(counts) <- names(vals)
    for (key in names(vals)) {
      ans[[key]] <- unname(vals[key])
      ans[[paste0(key, "_MCSE")]] <- sqrt(vals[key] * (1 - vals[key]) / counts[key])
    }
    ans$critical_theory_05 <- H0$critical_05[1]
    ans$critical_theory_01 <- H0$critical_01[1]
    adjusted <- s1_adjusted(d)
    for (key in setdiff(names(adjusted), names(ans))) ans[[key]] <- adjusted[[key]]
    ans$mean_Z_null <- mean(H0$Z); ans$var_Z_null <- var(H0$Z)
    ans$mean_estimate_null <- mean(H0$estimate)
    ans$mean_estimate_example1 <- mean(H1$estimate)
    ans$mean_estimate_example2 <- mean(H2$estimate)
    ans$mean_n0_used <- mean(H0$n0_used)
    ans$mean_labels_flipped_example2 <- mean(H2$labels_flipped)
    ans
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL; ans
}

# Estimate size-adjusted power using null simulations.
s1_adjusted <- function(raw) {
  groups <- split(raw, interaction(raw$method, raw$statistic, drop = TRUE))
  out <- lapply(groups, function(d) {
    H0 <- d$Z[d$scenario == "null"]; H1 <- d$Z[d$scenario == "example1"]
    H2 <- d$Z[d$scenario == "example2"]
    if (!length(H0) || !length(H1) || !length(H2) ||
        any(!is.finite(c(H0, H1, H2)))) stop("Power summaries require complete, finite statistics for H0, Example 1 and Example 2.")
    if (d$order[1] == "first") { H0 <- abs(H0); H1 <- abs(H1); H2 <- abs(H2) }
    cut <- quantile(H0, c(0.95, 0.99), type = 1, names = FALSE)
    ans <- d[1, c("study", "order", "n", "n1", "p", "rho", "method", "statistic")]
    ans$n_rep <- length(H0); ans$n_null_calibration <- length(H0)
    ans$n_rep_example1 <- length(H1); ans$n_rep_example2 <- length(H2)
    ans$critical_adj_05 <- cut[1]; ans$critical_adj_01 <- cut[2]
    ans$power_adj_example1_05 <- mean(H1 > cut[1]); ans$power_adj_example2_05 <- mean(H2 > cut[1])
    ans$power_adj_example1_01 <- mean(H1 > cut[2]); ans$power_adj_example2_01 <- mean(H2 > cut[2])

    for (example in 1:2) for (alpha in c("05", "01")) {
      key <- paste0("power_adj_example", example, "_", alpha)
      number <- if (example == 1L) length(H1) else length(H2)
      ans[[paste0(key, "_MCSE_conditional")]] <- sqrt(ans[[key]] * (1 - ans[[key]]) / number)
    }
    ans
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL; ans
}

s1_merge_rows <- function(previous, current, keys) {
  if (is.null(previous) || !nrow(previous)) return(current)
  old_key <- do.call(paste, c(previous[keys], sep = "|"))
  new_key <- do.call(paste, c(current[keys], sep = "|"))
  previous <- previous[!old_key %in% new_key, , drop = FALSE]
  columns <- union(names(current), names(previous))
  for (key in setdiff(columns, names(previous))) previous[[key]] <- rep(NA, nrow(previous))
  for (key in setdiff(columns, names(current))) current[[key]] <- rep(NA, nrow(current))
  rbind(previous[, columns, drop = FALSE], current[, columns, drop = FALSE])
}

s1_write_tables <- function(summary, cfg) {
  rates <- c("size_05", "size_01", "power_theory_example1_05", "power_adj_example1_05",
             "power_theory_example2_05", "power_adj_example2_05")
  for (ord in unique(summary$order)) {
    d <- summary[summary$order == ord, ]
    if (!nrow(d)) next
    d <- d[order(d$statistic, d$n1, d$n, match(d$method, c("Classical", "RIT", "BIT"))), ]
    dest <- file.path(cfg$output_dir, "study1")
    write.csv(d, file.path(dest, paste0(ord, "_order_size_power.csv")), row.names = FALSE)
    write.csv(d[, c("statistic", "method", "n", "n1", "n_rep", rates)],
              file.path(dest, paste0(ord, "_order_main_table.csv")), row.names = FALSE)
    prefix <- paste0("study1_", ord, "_")
    cols <- c("statistic", "n", "n1", "n_rep", rates)
    write.csv(d[d$n1 == cfg[[paste0(prefix, "fixed_n1")]], cols],
              file.path(dest, paste0("table_", ord, "_fixed_n1.csv")), row.names = FALSE)
    write.csv(d[d$n == cfg[[paste0(prefix, "fixed_n")]], cols],
              file.path(dest, paste0("table_", ord, "_fixed_n.csv")), row.names = FALSE)
  }
}

# Compare the empirical size and power of the classical tests.
run_study1 <- function(cfg = study1_config) {
  settings <- s1_settings(cfg)
  if (any(settings$n1 < 2 | settings$n - settings$n1 < 2) || cfg$p < cfg$active_p ||
      abs(cfg$rho) >= 1 || cfg$T_sim < 1L || cfg$num_cores < 1L ||
      cfg$progress_batch < 1L || cfg$block_size < 1L) stop("Invalid sample size, dimension or computation settings.")
  selected <- settings[settings$order %in% cfg$run_orders, ]
  if (!nrow(selected)) stop("No settings selected.")
  for (sub in c("", "study1", "checkpoints")) {
    dir.create(file.path(cfg$output_dir, sub), recursive = TRUE, showWarnings = FALSE)
  }
  fun_env <- environment(run_study1)
  fun_names <- ls(envir = fun_env, pattern = "^s1_")
  signature_cfg <- cfg[setdiff(names(cfg), c("T_sim", "num_cores", "progress_batch", "output_dir",
                                          "run_orders"))]
  signature <- list(config = signature_cfg, functions = lapply(mget(fun_names, fun_env),
                                                              function(f) list(formals(f), body(f))))
  manifest_file <- file.path(cfg$output_dir, "run_manifest.rds")
  group_seeds <- s1_group_seeds(cfg$seed, nrow(settings) + 1L)
  if (file.exists(manifest_file)) {
    previous <- readRDS(manifest_file)
    if (!identical(previous$signature, signature)) {
      stop("This directory contains results from different settings or a different code version. Choose a new output_dir.")
    }
  }
  saveRDS(list(config = cfg, settings = settings, group_seeds = group_seeds,
               signature = signature, RNGkind = RNGkind(), session = sessionInfo()), manifest_file)
  write.csv(settings, file.path(cfg$output_dir, "settings.csv"), row.names = FALSE)
  capture.output(dput(cfg), file = file.path(cfg$output_dir, "config_used.txt"))
  capture.output(sessionInfo(), file = file.path(cfg$output_dir, "sessionInfo.txt"))
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
  cat(sprintf("Using %d R workers with one thread each.\nStudy 1 runs %d replications per setting for the classical tests.\n",
              cfg$num_cores, cfg$T_sim))
  cat("First-order tests are two-sided. Second-order tests use an upper-tailed normal approximation in high dimensions. No permutations are used.\n")
  cat("Power uses theoretical cutoffs (theory) or cutoffs from independent H0 simulations (adj). The main tables use alpha = 0.05. Detailed tables also include alpha = 0.01.\n")
  cl <- parallel::makePSOCKcluster(cfg$num_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, fun_names, envir = fun_env)
  invisible(parallel::clusterEvalQ(cl, {
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
               VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
      RhpcBLASctl::blas_set_num_threads(1L); RhpcBLASctl::omp_set_num_threads(1L)
    }
    NULL
  }))
  summary_path <- file.path(cfg$output_dir, "all_size_power.csv")
  adjusted_path <- file.path(cfg$output_dir, "all_size_adjusted_power.csv")
  timing_path <- file.path(cfg$output_dir, "timing.csv")
  all_summary <- if (file.exists(summary_path)) read.csv(summary_path) else NULL
  all_adjusted <- if (file.exists(adjusted_path)) read.csv(adjusted_path) else NULL
  all_timing <- if (file.exists(timing_path)) read.csv(timing_path) else NULL
  for (j in seq_len(nrow(selected))) {
    setting <- selected[j, ]; key <- sprintf("study%d_%s_n%d_n1_%d", setting$study, setting$order,
                                            setting$n, setting$n1)
    cat(sprintf("\nSetting %d/%d, Study %d / %s, n=%d, n1=%d, p=%d%s\n",
                j, nrow(selected), setting$study, setting$order, setting$n, setting$n1, setting$p, ""))
    path <- file.path(cfg$output_dir, "checkpoints", paste0(key, ".rds"))
    ans <- s1_batches(cl, s1_tasks(group_seeds[[setting$setting_id + 1L]], cfg$T_sim),
                      s1_once, list(setting = setting, cfg = cfg), path, key, cfg$progress_batch)
    dest <- file.path(cfg$output_dir, paste0("study", setting$study))
    write.csv(ans$raw, file.path(dest, paste0(key, "_replications.csv")), row.names = FALSE)
    summary <- s1_summary(ans$raw)
    all_summary <- s1_merge_rows(all_summary, summary, c("study", "order", "n", "n1"))
    extra <- s1_adjusted(ans$raw)
    all_adjusted <- s1_merge_rows(all_adjusted, extra, c("study", "order", "n", "n1"))
    all_timing <- s1_merge_rows(all_timing,
      data.frame(task = key, n_rep = cfg$T_sim, wall_sec = ans$wall_sec), "task")
    print(summary[, c("statistic", "method", "n_rep", "size_05", "size_01",
                       "power_theory_example1_05", "power_adj_example1_05",
                       "power_theory_example2_05", "power_adj_example2_05")], digits = 5, row.names = FALSE)
    cat(sprintf("Total elapsed time for all tests in this setting was %.2f seconds.\n", ans$wall_sec))
    write.csv(all_summary, summary_path, row.names = FALSE)
    s1_write_tables(all_summary, cfg)
    write.csv(all_adjusted, adjusted_path, row.names = FALSE)
    for (study in unique(all_adjusted$study)) {
      write.csv(all_adjusted[all_adjusted$study == study, ],
                file.path(cfg$output_dir, paste0("study", study), "size_adjusted_power.csv"), row.names = FALSE)
    }
    write.csv(all_timing, timing_path, row.names = FALSE)
  }
  cat("\nDone. Results saved in ", normalizePath(cfg$output_dir, winslash = "/"), "\n", sep = "")
  invisible(list(summary = all_summary, adjusted = all_adjusted, timing = all_timing))
}

if (!isTRUE(getOption("study1.functions_only", FALSE))) {
  study1_results <- run_study1(study1_config)
}
