study2_config <- list(
  T_sim = 5000L, num_cores = 18L, progress_batch = 180L,
  study2_first_n = c(50000L, 100000L, 200000L),
  study2_first_n1 = c(50L, 100L, 200L, 500L),
  study2_second_n = c(2000L, 3000L, 5000L),
  study2_second_n1 = c(20L, 30L, 50L, 100L),
  p = 50L, rho = 0.2, active_p = 10L,
  study2_first_mean_shift = 0.20, study2_first_logistic_beta = 0.20,
  study2_second_mean_shift = 0.25, study2_second_logistic_beta = 0.20,
  s_multiplier = 2, first_s_fixed = c(5, 10, 15), second_s_fixed = c(5, 10, 15),
  block_size = 512L, n_calibration = 3000L, T_calibration = 80L,
  seed = 20261126L, run_orders = c("first", "second"),
  output_dir = "study2_first_second_5000_s5_10_15_2logn_results"
)

s2_settings <- function(cfg) {
  out <- list()
  for (ord in c("first", "second")) {
    prefix <- paste0("study2_", ord, "_")
    g <- expand.grid(n = cfg[[paste0(prefix, "n")]],
                     n1 = cfg[[paste0(prefix, "n1")]], KEEP.OUT.ATTRS = FALSE)
    g$study <- 2L; g$order <- ord
    g$p <- if (ord == "first") 1L else cfg$p
    g$rho <- if (ord == "first") 0 else cfg$rho
    g$mean_shift <- cfg[[paste0("study2_", ord, "_mean_shift")]]
    g$logistic_beta <- cfg[[paste0("study2_", ord, "_logistic_beta")]]
    g$s <- cfg$s_multiplier * log(g$n)
    g$bit_n0_target <- g$s * g$n1
    g$bit_probability <- g$bit_n0_target / (g$n - g$n1)
    out[[length(out) + 1L]] <- g
  }
  out <- do.call(rbind, out); rownames(out) <- NULL
  out$setting_id <- 16L + seq_len(nrow(out))
  out
}

s2_set_seed <- function(seed) assign(".Random.seed", seed, envir = .GlobalEnv)

s2_group_seeds <- function(seed, count) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed); state <- .Random.seed
  out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- state; state <- parallel::nextRNGStream(state)
  }
  out
}

s2_tasks <- function(group_seed, count, stride = 3L) {

  state <- group_seed; out <- vector("list", count)
  for (i in seq_len(count)) {
    out[[i]] <- list(replication = i, seed = state)
    for (j in seq_len(stride)) state <- parallel::nextRNGSubStream(state)
  }
  out
}

s2_progress <- function(label, done, total, elapsed, added) {
  filled <- floor(26 * done / total)
  eta <- if (done == total) "0.0" else if (added > 0L) {
    sprintf("%.1f", elapsed / added * (total - done) / 60)
  } else "--"
  cat(sprintf("\r%s [%s%s] %5.1f%% | %d/%d replications complete, %d left, ETA %s min    ",
              label, strrep("=", filled), strrep(" ", 26 - filled),
              100 * done / total, done, total, total - done, eta))
  flush.console()
}

s2_batches <- function(cl, tasks, fun, args, file, label, batch_size) {
  if (!file.exists(file) && file.exists(paste0(file, ".bak"))) {
    if (!file.rename(paste0(file, ".bak"), file)) stop("Could not restore checkpoint ", file)
  }
  state <- if (file.exists(file)) readRDS(file) else {
    list(done = 0L, chunks = list(), wall_sec = 0)
  }
  total <- length(tasks); initial <- state$done; elapsed <- 0
  if (initial > total) stop("The number of saved replications exceeds T_sim. Restore T_sim or use a new output directory.")
  s2_progress(label, initial, total, 0, 0)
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
    s2_progress(label, state$done, total, elapsed, state$done - initial)
  }
  cat("\n")
  list(raw = do.call(rbind, state$chunks), wall_sec = state$wall_sec)
}

s2_adjust_labels <- function(Y, n1) {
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

s2_generate_X <- function(n, p, rho) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  if (p > 1L) for (j in 2:p) {
    X[, j] <- rho * X[, j - 1L] + sqrt(1 - rho^2) * X[, j]
  }
  X
}

# Generate a sample with the specified number of cases.
s2_generate <- function(setting, scenario, cfg) {
  n <- setting$n; n1 <- setting$n1; n0 <- n - n1
  first <- setting$order == "first"
  prefix <- "study2_"
  ord <- if (first) "first" else "second"
  mean_shift <- cfg[[paste0(prefix, ord, "_mean_shift")]]
  logistic_beta <- cfg[[paste0(prefix, ord, "_logistic_beta")]]
  X <- if (first) rnorm(n) else s2_generate_X(n, cfg$p, cfg$rho)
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
    Y <- s2_adjust_labels(Y, n1)
  }
  list(X = X, Y = Y, raw_n1 = raw_n1, labels_flipped = flips)
}

s2_distances <- function(X, Y) {
  xx <- rowSums(X^2); yy <- rowSums(Y^2); xy <- tcrossprod(X, Y)
  cosine <- (1 + xy) / outer(sqrt(1 + xx), sqrt(1 + yy))
  list(dcov = sqrt(pmax(outer(xx, yy, "+") - 2 * xy, 0)),
       IPcov = acos(pmin(pmax(cosine, -1), 1)))
}

s2_within <- function(X, block_size, keep = NULL, details = FALSE) {
  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- selected <- square <- setNames(numeric(2L), metrics)
  rows <- if (details) matrix(0, n, 2L, dimnames = list(NULL, metrics)) else NULL
  if (n < 2L) return(list(total = total, selected = selected, square = square, rows = rows))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- s2_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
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

s2_Uxx <- function(M, n) {
  (M$square - 2 * colSums(M$rows^2) / (n - 2) +
     M$total^2 / ((n - 1) * (n - 2))) / (n * (n - 3))
}

s2_kendall_sum <- function(X1, sorted_X0) {

  less <- findInterval(X1, sorted_X0, left.open = TRUE)
  less_equal <- findInterval(X1, sorted_X0)
  sum(less + less_equal - length(sorted_X0))
}

s2_first_stat <- function(X1, X0, target) {
  c(Pearson = (length(X0) * mean(X1) - sum(X0)) / target,
    Kendall = s2_kendall_sum(X1, sort(X0)) / (length(X1) * target))
}

s2_first_variance <- function(a, b, target, sigma2, bit) {
  if (!bit) return(c(Pearson = sigma2 * (1 + a / b), Kendall = (a + b + 1) / (3 * b)))
  q <- target / b
  c(Pearson = sigma2 * (1 + a / target + (1 - q) / target),
    Kendall = (1 + a / target + (2 - q) / target) / 3)
}

s2_second_stat <- function(case_sum, control_sum, cross_sum, a, m, target) {
  if (m < 2L) return(c(dcov = 0, IPcov = 0))
  (4 * (m - 1) * (a - 1) * cross_sum - 2 * a * (a - 1) * control_sum -
     2 * m * (m - 1) * case_sum) / (a * (a - 1) * target * (target - 1))
}

s2_second_variance <- function(a, b, target, xi02) {

  q <- target / b
  B2 <- b * (b - 1) * q^2
  B3 <- B2 * (b - 2) * q; B4 <- B3 * (b - 3) * q
  (2 * xi02 * a / (a - 1) * (B4 + 4 * B3 + 2 * B2) +
     4 * xi02 * a * (B3 + B2) + 2 * xi02 * a^2 * B2) /
    (target^2 * (target - 1)^2)
}

s2_RB_rows <- function(T_value, variance, setting, method, m, target, sigma2 = NA_real_) {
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

# Compare RIT and BIT using Pearson and Kendall statistics.
s2_RB_first <- function(data, setting, cfg) {
  X1 <- data$X[data$Y == 1L]; X0 <- data$X[data$Y == 0L]
  a <- length(X1); b <- length(X0)
  rules <- s2_first_bit_settings(setting$n, a, cfg)

  sigma2 <- var(data$X)
  keep <- outer(runif(b), rules$inclusion_probability, "<")
  colnames(keep) <- rules$method
  records <- vector("list", 1L + nrow(rules))
  records[[1L]] <- s2_RB_rows(s2_first_stat(X1, X0, b),
                              s2_first_variance(a, b, b, sigma2, FALSE),
                              setting, "RIT", b, b, sigma2)
  for (k in seq_len(nrow(rules))) {
    m <- sum(keep[, k]); target <- rules$n0_target[k]
    local_setting <- setting; local_setting$s <- rules$s[k]
    ans <- s2_RB_rows(s2_first_stat(X1, X0[keep[, k]], target),
                      s2_first_variance(a, b, target, sigma2, TRUE),
                      local_setting, "BIT", m, target, sigma2)
    ans$method <- rules$method[k]
    records[[k + 1L]] <- ans
  }
  do.call(rbind, records)
}

s2_first_bit_settings <- function(n, n1, cfg) {
  s <- c(cfg$first_s_fixed, cfg$s_multiplier * log(n))
  method <- c(paste0("BIT_s", cfg$first_s_fixed), "BIT_2logn")
  target <- s * n1
  if (any(!is.finite(s) | s < 1 | target <= 1 | target >= n - n1) ||
      anyDuplicated(method)) stop("First-order BIT requires s >= 1 and 1 < s*n1 < n-n1.")
  data.frame(method = method, s = s, n0_target = target,
             inclusion_probability = target / (n - n1))
}

s2_bit_settings <- function(n, n1, cfg) {
  s <- c(cfg$second_s_fixed, cfg$s_multiplier * log(n))
  method <- c(paste0("BIT_s", cfg$second_s_fixed), "BIT_2logn")
  target <- s * n1
  if (any(!is.finite(s) | s < 1 | target <= 1 | target >= n - n1) ||
      anyDuplicated(method)) stop("Second-order BIT requires s >= 1 and 1 < s*n1 < n-n1.")
  data.frame(method = method, s = s, n0_target = target,
             inclusion_probability = target / (n - n1))
}

s2_within_many <- function(X, block_size, keep) {

  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- setNames(numeric(2L), metrics)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), metrics))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- s2_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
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

s2_cross_many <- function(X0, X1, keep, block_size) {
  total <- c(dcov = 0, IPcov = 0)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), names(total)))
  for (i0 in seq.int(1L, nrow(X0), by = block_size)) {
    i <- seq.int(i0, min(nrow(X0), i0 + block_size - 1L))
    for (j0 in seq.int(1L, nrow(X1), by = block_size)) {
      j <- seq.int(j0, min(nrow(X1), j0 + block_size - 1L))
      distances <- s2_distances(X0[i, , drop = FALSE], X1[j, , drop = FALSE])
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

# Compare RIT and BIT using dcov and IPcov.
s2_RB_second <- function(data, setting, cfg, xi02) {
  X1 <- data$X[data$Y == 1L, , drop = FALSE]
  X0 <- data$X[data$Y == 0L, , drop = FALSE]
  a <- nrow(X1); b <- nrow(X0)
  rules <- s2_bit_settings(setting$n, a, cfg)
  keep <- outer(runif(b), rules$inclusion_probability, "<")
  colnames(keep) <- rules$method
  C <- s2_within(X1, cfg$block_size)$total
  A <- s2_within_many(X0, cfg$block_size, keep)
  B <- s2_cross_many(X0, X1, keep, cfg$block_size)
  records <- vector("list", 1L + nrow(rules))
  records[[1L]] <- s2_RB_rows(s2_second_stat(C, A$total, B$total, a, b, b),
                              s2_second_variance(a, b, b, xi02), setting, "RIT", b, b)
  for (k in seq_len(nrow(rules))) {
    m <- sum(keep[, k]); target <- rules$n0_target[k]
    local_setting <- setting; local_setting$s <- rules$s[k]
    ans <- s2_RB_rows(s2_second_stat(C, A$selected[k, ], B$selected[k, ], a, m, target),
                      s2_second_variance(a, b, target, xi02), local_setting, "BIT", m, target)
    ans$method <- rules$method[k]
    records[[k + 1L]] <- ans
  }
  do.call(rbind, records)
}

# Estimate the variance components for dcov and IPcov.
s2_xi_once <- function(task, cfg) {
  s2_set_seed(task$seed)
  X <- s2_generate_X(cfg$n_calibration, cfg$p, cfg$rho)
  xi <- 4 * s2_Uxx(s2_within(X, cfg$block_size, details = TRUE), nrow(X))
  data.frame(replication = task$replication, dcov = unname(xi[1]), IPcov = unname(xi[2]))
}

# Evaluate RIT and BIT under the null and both alternatives.
s2_once <- function(task, setting, cfg, xi02) {
  state <- task$seed; out <- vector("list", 3L)
  scenarios <- c("null", "example1", "example2")
  for (j in seq_along(scenarios)) {
    s2_set_seed(state)
    data <- s2_generate(setting, scenarios[j], cfg)
    ans <- if (setting$order == "first") s2_RB_first(data, setting, cfg) else s2_RB_second(data, setting, cfg, xi02)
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

s2_summary <- function(raw) {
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
    adjusted <- s2_adjusted(d)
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
s2_adjusted <- function(raw) {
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

s2_merge_rows <- function(previous, current, keys) {
  if (is.null(previous) || !nrow(previous)) return(current)
  old_key <- do.call(paste, c(previous[keys], sep = "|"))
  new_key <- do.call(paste, c(current[keys], sep = "|"))
  previous <- previous[!old_key %in% new_key, , drop = FALSE]
  columns <- union(names(current), names(previous))
  for (key in setdiff(columns, names(previous))) previous[[key]] <- rep(NA, nrow(previous))
  for (key in setdiff(columns, names(current))) current[[key]] <- rep(NA, nrow(current))
  rbind(previous[, columns, drop = FALSE], current[, columns, drop = FALSE])
}

s2_write_second_tables <- function(d, cfg, rates) {
  dest <- file.path(cfg$output_dir, "study2")
  methods <- c("RIT", paste0("BIT_s", cfg$second_s_fixed), "BIT_2logn")
  d <- d[order(d$statistic, d$n1, d$n, match(d$method, methods)), ]
  write.csv(d, file.path(dest, "second_order_size_power.csv"), row.names = FALSE)
  write.csv(d[, c("statistic", "method", "n", "n1", "s", "n_rep", rates)],
            file.path(dest, "second_order_main_table.csv"), row.names = FALSE)
  for (metric in unique(d$statistic)) {
    e <- d[d$statistic == metric, ]
    for (rate in rates) {
      tab <- unique(e[, c("n", "n1")]); tab <- tab[order(tab$n1, tab$n), ]
      for (method in methods) tab[[method]] <- vapply(seq_len(nrow(tab)), function(i) {
        value <- e[e$n == tab$n[i] & e$n1 == tab$n1[i] & e$method == method, rate]
        if (length(value) != 1L) stop("A method is missing or duplicated in the second-order summary.")
        value
      }, numeric(1))
      write.csv(tab, file.path(dest, paste0("table_", metric, "_", rate, ".csv")), row.names = FALSE)
    }
    blocks <- list()
    for (example in 1:2) for (kind in c("theory", "adj")) {
      rate <- paste0("power_", kind, "_example", example, "_05")
      tab <- unique(e[, c("n", "n1")]); tab <- tab[order(tab$n1, tab$n), ]
      tab$example <- example; tab$calibration <- kind
      for (method in methods) tab[[method]] <- vapply(seq_len(nrow(tab)), function(i) {
        e[e$n == tab$n[i] & e$n1 == tab$n1[i] & e$method == method, rate]
      }, numeric(1))
      blocks[[length(blocks) + 1L]] <- tab
    }
    write.csv(do.call(rbind, blocks), file.path(dest, paste0("table_", metric, "_power_05.csv")), row.names = FALSE)
  }
}

s2_write_first_tables <- function(d, cfg, rates) {
  dest <- file.path(cfg$output_dir, "study2")
  methods <- c("RIT", paste0("BIT_s", cfg$first_s_fixed), "BIT_2logn")
  d <- d[order(d$statistic, d$n1, d$n, match(d$method, methods)), ]
  write.csv(d, file.path(dest, "first_order_size_power.csv"), row.names = FALSE)
  write.csv(d[, c("statistic", "method", "n", "n1", "s", "n_rep", rates)],
            file.path(dest, "first_order_main_table.csv"), row.names = FALSE)
  for (metric in unique(d$statistic)) {
    e <- d[d$statistic == metric, ]
    for (rate in rates) {
      tab <- unique(e[, c("n", "n1")]); tab <- tab[order(tab$n1, tab$n), ]
      for (method in methods) tab[[method]] <- vapply(seq_len(nrow(tab)), function(i) {
        value <- e[e$n == tab$n[i] & e$n1 == tab$n1[i] & e$method == method, rate]
        if (length(value) != 1L) stop("A method is missing or duplicated in the first-order summary.")
        value
      }, numeric(1))
      write.csv(tab, file.path(dest, paste0("table_", metric, "_", rate, ".csv")), row.names = FALSE)
    }
    blocks <- list()
    for (example in 1:2) for (kind in c("theory", "adj")) {
      rate <- paste0("power_", kind, "_example", example, "_05")
      tab <- unique(e[, c("n", "n1")]); tab <- tab[order(tab$n1, tab$n), ]
      tab$example <- example; tab$calibration <- kind
      for (method in methods) tab[[method]] <- vapply(seq_len(nrow(tab)), function(i) {
        e[e$n == tab$n[i] & e$n1 == tab$n1[i] & e$method == method, rate]
      }, numeric(1))
      blocks[[length(blocks) + 1L]] <- tab
    }
    write.csv(do.call(rbind, blocks), file.path(dest, paste0("table_", metric, "_power_05.csv")), row.names = FALSE)
  }
}

s2_write_tables <- function(summary, cfg) {
  rates <- c("size_05", "size_01", "power_theory_example1_05", "power_adj_example1_05",
             "power_theory_example2_05", "power_adj_example2_05")
  for (study in unique(summary$study)) for (ord in unique(summary$order)) {
    d <- summary[summary$study == study & summary$order == ord, ]
    if (!nrow(d)) next
    if (study == 2L && ord == "second") { s2_write_second_tables(d, cfg, rates); next }
    if (study == 2L && ord == "first") { s2_write_first_tables(d, cfg, rates); next }
  }
}

# Compare the empirical size and power of RIT and BIT.
run_study2 <- function(cfg = study2_config) {
  settings <- s2_settings(cfg)
  bit <- settings[settings$study == 2L, ]
  if (any(settings$n1 < 2 | settings$n - settings$n1 < 2) || cfg$p < cfg$active_p ||
      abs(cfg$rho) >= 1 || cfg$T_sim < 1L || cfg$n_calibration < 4L || cfg$T_calibration < 2L ||
      cfg$num_cores < 1L || cfg$progress_batch < 1L) stop("Invalid sample size, dimension or computation settings.")
  if (any(bit$bit_probability >= 1 | bit$s < 1 | bit$bit_probability <= 0 | bit$bit_n0_target <= 1)) {
    stop("BIT requires s >= 1 and 1 < s*n1 < n-n1. Adjust the settings without truncating the sampling probability.")
  }
  second_bit <- settings[settings$study == 2L & settings$order == "second", ]
  bit_rules <- do.call(rbind, lapply(seq_len(nrow(second_bit)), function(i) {
    z <- second_bit[i, ]
    cbind(data.frame(n = z$n, n1 = z$n1), s2_bit_settings(z$n, z$n1, cfg))
  }))
  first_bit <- settings[settings$study == 2L & settings$order == "first", ]
  first_bit_rules <- do.call(rbind, lapply(seq_len(nrow(first_bit)), function(i) {
    z <- first_bit[i, ]
    cbind(data.frame(n = z$n, n1 = z$n1), s2_first_bit_settings(z$n, z$n1, cfg))
  }))
  selected <- settings[settings$order %in% cfg$run_orders, ]
  if (!nrow(selected)) stop("No settings selected.")
  for (sub in c("", "study2", "checkpoints")) {
    dir.create(file.path(cfg$output_dir, sub), recursive = TRUE, showWarnings = FALSE)
  }
  fun_env <- environment(run_study2)
  fun_names <- ls(envir = fun_env, pattern = "^s2_")
  signature_cfg <- cfg[setdiff(names(cfg), c("T_sim", "num_cores", "progress_batch", "output_dir",
                                          "run_orders"))]
  signature <- list(config = signature_cfg, functions = lapply(mget(fun_names, fun_env),
                                                              function(f) list(formals(f), body(f))))
  manifest_file <- file.path(cfg$output_dir, "run_manifest.rds")
  group_seeds <- s2_group_seeds(cfg$seed, max(settings$setting_id) + 1L)
  if (file.exists(manifest_file)) {
    previous <- readRDS(manifest_file)
    if (!identical(previous$signature, signature)) {
      stop("This directory contains results from different settings or a different code version. Choose a new output_dir.")
    }
  }
  saveRDS(list(config = cfg, settings = settings, group_seeds = group_seeds,
               signature = signature, RNGkind = RNGkind(), session = sessionInfo()), manifest_file)
  write.csv(settings, file.path(cfg$output_dir, "settings.csv"), row.names = FALSE)
  write.csv(bit_rules, file.path(cfg$output_dir, "second_order_bit_settings.csv"), row.names = FALSE)
  write.csv(first_bit_rules, file.path(cfg$output_dir, "first_order_bit_settings.csv"), row.names = FALSE)
  capture.output(dput(cfg), file = file.path(cfg$output_dir, "config_used.txt"))
  capture.output(sessionInfo(), file = file.path(cfg$output_dir, "sessionInfo.txt"))
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
  cat(sprintf("Using %d R workers with one thread each.\nStudy 2 runs %d replications per setting. First- and second-order tests compare RIT with BIT at s = 5, 10, 15, 2*log(n).\n",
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
  xi02 <- NULL
  if (any(selected$study == 2L & selected$order == "second")) {
    cat("\nCalibrating variances under H0 on independent samples for the second-order tests in Study 2.\n")
    cal <- s2_batches(cl, s2_tasks(group_seeds[[1]], cfg$T_calibration, stride = 1L),
                      s2_xi_once, list(cfg = cfg),
                      file.path(cfg$output_dir, "checkpoints", "xi.rds"), "xi calibration", cfg$progress_batch)
    xi02 <- colMeans(cal$raw[, c("dcov", "IPcov")])
    if (any(!is.finite(xi02) | xi02 <= 0)) stop("The calibrated xi must be finite and positive.")
    xi_table <- data.frame(statistic = names(xi02), p = cfg$p, rho = cfg$rho,
                            n_calibration = cfg$n_calibration, T_calibration = cfg$T_calibration,
                            xi02 = unname(xi02), xi11 = unname(xi02) / 4, xi20 = unname(xi02),
                            MCSE = apply(cal$raw[, c("dcov", "IPcov")], 2, sd) / sqrt(cfg$T_calibration))
    write.csv(xi_table, file.path(cfg$output_dir, "xi_calibration.csv"), row.names = FALSE)
    write.csv(cal$raw, file.path(cfg$output_dir, "xi_calibration_replications.csv"), row.names = FALSE)
    all_timing <- s2_merge_rows(all_timing,
      data.frame(task = "xi_calibration", n_rep = cfg$T_calibration, wall_sec = cal$wall_sec), "task")
  }
  for (j in seq_len(nrow(selected))) {
    setting <- selected[j, ]; key <- sprintf("study%d_%s_n%d_n1_%d", setting$study, setting$order,
                                            setting$n, setting$n1)
    cat(sprintf("\nSetting %d/%d, Study %d / %s, n=%d, n1=%d, p=%d%s\n",
                j, nrow(selected), setting$study, setting$order, setting$n, setting$n1, setting$p,
                if (setting$study == 2L) ", s = 5, 10, 15, 2*log(n)" else ""))
    path <- file.path(cfg$output_dir, "checkpoints", paste0(key, ".rds"))
    ans <- s2_batches(cl, s2_tasks(group_seeds[[setting$setting_id + 1L]], cfg$T_sim),
                      s2_once, list(setting = setting, cfg = cfg, xi02 = xi02), path, key, cfg$progress_batch)
    dest <- file.path(cfg$output_dir, paste0("study", setting$study))
    write.csv(ans$raw, file.path(dest, paste0(key, "_replications.csv")), row.names = FALSE)
    summary <- s2_summary(ans$raw)
    all_summary <- s2_merge_rows(all_summary, summary, c("study", "order", "n", "n1"))
    extra <- s2_adjusted(ans$raw)
    all_adjusted <- s2_merge_rows(all_adjusted, extra, c("study", "order", "n", "n1"))
    all_timing <- s2_merge_rows(all_timing,
      data.frame(task = key, n_rep = cfg$T_sim, wall_sec = ans$wall_sec), "task")
    print(summary[, c("statistic", "method", "n_rep", "size_05", "size_01",
                       "power_theory_example1_05", "power_adj_example1_05",
                       "power_theory_example2_05", "power_adj_example2_05")], digits = 5, row.names = FALSE)
    cat(sprintf("Total elapsed time for all tests in this setting was %.2f seconds.\n", ans$wall_sec))
    write.csv(all_summary, summary_path, row.names = FALSE)
    s2_write_tables(all_summary, cfg)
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

if (!isTRUE(getOption("study2.functions_only", FALSE))) {
  study2_results <- run_study2(study2_config)
}
