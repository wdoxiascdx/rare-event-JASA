lp_case_sizes <- function(n, first = FALSE) {
  n1 <- if (first) sqrt(n) / 2 else ceiling(sqrt(n))
  if (any(n1 != floor(n1))) stop("First-order tests require sqrt(n)/2 to be an integer.")
  data.frame(n1 = as.integer(n1), n = as.integer(n))
}

study3_config <- list(
  first_settings = lp_case_sizes(c(10000L, 40000L, 160000L, 1000000L), first = TRUE),
  second_settings = expand.grid(n1 = c(20L, 30L, 50L, 100L), n = c(2000L, 3000L, 5000L)),
  first_delta0_values = 1:3,
  second_delta0_values = 1:3,
  p = 50L, rho = 0.2,
  signal_dimensions = 10L, mean_shift = 1,
  first_mean_shift = 1,
  s_multiplier = 2, first_s_fixed = c(5, 10, 15),
  second_s_fixed = c(5, 10, 15), alpha = 0.05,
  T_sim = 5000L,
  run_stages = c("first", "second"),
  num_cores = 18L,
  progress_batch = 180L,
  block_size = 512L,
  n_calibration = 1000L, T_calibration = 80L,
  seed = 20261126L,
  output_dir = "study3_first_second_s5_10_15_2logn_alpha05"
)

lp_group_seeds <- function(seed, count) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  state <- .Random.seed
  result <- vector("list", count)
  for (i in seq_len(count)) {
    result[[i]] <- state
    state <- parallel::nextRNGStream(state)
  }
  result
}

lp_rep_seeds <- function(group_seed, count) {
  result <- vector("list", count)
  state <- group_seed
  for (i in seq_len(count)) {
    result[[i]] <- state
    state <- parallel::nextRNGSubStream(state)
  }
  result
}

lp_set_seed <- function(seed) {
  assign(".Random.seed", seed, envir = .GlobalEnv)
}

lp_progress <- function(label, done, total, elapsed, newly_done) {
  filled <- floor(26 * done / total)
  eta <- if (done == total) 0 else if (newly_done > 0) {
    elapsed / newly_done * (total - done)
  } else NA_real_
  eta_text <- if (is.na(eta)) "pending" else sprintf("%.1f min", eta / 60)
  cat(sprintf("\r%s [%s%s] %5.1f%% | %d/%d replications complete, %d left, ETA %s    ",
              label, strrep("=", filled), strrep(" ", 26 - filled),
              100 * done / total, done, total, total - done, eta_text))
  flush.console()
}

lp_generate_X <- function(n, p, rho) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  if (p > 1L) for (j in 2:p) {
    X[, j] <- rho * X[, j - 1L] + sqrt(1 - rho^2) * X[, j]
  }
  X
}

lp_distances <- function(X, Y) {
  xx <- rowSums(X^2)
  yy <- rowSums(Y^2)
  xy <- tcrossprod(X, Y)
  cosine <- (1 + xy) / outer(sqrt(1 + xx), sqrt(1 + yy))
  list(dcov = sqrt(pmax(outer(xx, yy, "+") - 2 * xy, 0)),
       IPcov = acos(pmin(pmax(cosine, -1), 1)))
}

lp_within <- function(X, block_size, keep = NULL, details = FALSE) {
  n <- nrow(X)
  metrics <- c("dcov", "IPcov")
  total <- selected <- square <- setNames(numeric(2L), metrics)
  rows <- if (details) matrix(0, n, 2L, dimnames = list(NULL, metrics)) else NULL
  if (n < 2L) return(list(total = total, selected = selected, square = square, rows = rows))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- lp_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
      same <- ii == jj
      weight <- if (same) 1 else 2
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

lp_cross <- function(X0, X1, keep, block_size) {
  total <- selected <- c(dcov = 0, IPcov = 0)
  for (i0 in seq.int(1L, nrow(X0), by = block_size)) {
    i <- seq.int(i0, min(nrow(X0), i0 + block_size - 1L))
    for (j0 in seq.int(1L, nrow(X1), by = block_size)) {
      j <- seq.int(j0, min(nrow(X1), j0 + block_size - 1L))
      distances <- lp_distances(X0[i, , drop = FALSE], X1[j, , drop = FALSE])
      for (metric in names(total)) {
        D <- distances[[metric]]
        total[metric] <- total[metric] + sum(D)
        selected[metric] <- selected[metric] + sum(D[keep[i], , drop = FALSE])
      }
    }
  }
  list(total = total, selected = selected)
}

# Estimate the variance components for the second-order tests.
lp_xi_once <- function(task, cfg) {
  lp_set_seed(task$seed)
  X <- lp_generate_X(cfg$n_calibration, cfg$p, cfg$rho)
  M <- lp_within(X, cfg$block_size, details = TRUE)
  n <- nrow(X)
  xi <- 4 * (M$square - 2 * colSums(M$rows^2) / (n - 2) +
               M$total^2 / ((n - 1) * (n - 2))) / (n * (n - 3))
  data.frame(replication = task$replication, dcov = unname(xi["dcov"]),
             IPcov = unname(xi["IPcov"]), worker_pid = Sys.getpid())
}

lp_second_stat <- function(case_sum, control_sum, cross_sum, n1, m, target) {
  if (m < 2L) return(c(dcov = 0, IPcov = 0))
  (4 * (m - 1) * (n1 - 1) * cross_sum -
     2 * n1 * (n1 - 1) * control_sum - 2 * m * (m - 1) * case_sum) /
    (n1 * (n1 - 1) * target * (target - 1))
}

lp_second_variance <- function(n1, n0, target, xi02) {

  prob <- target / n0
  B2 <- n0 * (n0 - 1) * prob^2
  B3 <- B2 * (n0 - 2) * prob
  B4 <- B3 * (n0 - 3) * prob
  (2 * xi02 * n1 / (n1 - 1) * (B4 + 4 * B3 + 2 * B2) +
     4 * xi02 * n1 * (B3 + B2) + 2 * xi02 * n1^2 * B2) /
    (target^2 * (target - 1)^2)
}

lp_kendall_sum <- function(X1, sorted_X0) {

  less <- findInterval(X1, sorted_X0, left.open = TRUE)
  less_equal <- findInterval(X1, sorted_X0)
  sum(less + less_equal - length(sorted_X0))
}

lp_first_stat <- function(X1, control_sum, sorted_X0, target) {
  m <- length(sorted_X0)
  c(Pearson = (m * mean(X1) - control_sum) / target,
    Kendall = lp_kendall_sum(X1, sorted_X0) / (length(X1) * target))
}

lp_first_variance <- function(n1, n0, target, sigma2, bit) {

  if (!bit) return(c(Pearson = sigma2 * (1 + n1 / n0),
                    Kendall = (n1 + n0 + 1) / (3 * n0)))
  prob <- target / n0
  c(Pearson = sigma2 * (1 + n1 / target + (1 - prob) / target),
    Kendall = (1 + n1 / target + (2 - prob) / target) / 3)
}

lp_record <- function(T_value, variance, setting, cfg, task, method, delta0,
                      signal_count, m, target, sigma2 = NA_real_) {
  first <- setting$stage == "first"
  scale <- if (first) sqrt(setting$n1) else setting$n1
  Z <- scale * T_value / sqrt(variance)
  critical <- qnorm(if (first) 1 - cfg$alpha / 2 else 1 - cfg$alpha)
  p_value <- if (first) 2 * pnorm(abs(Z), lower.tail = FALSE) else pnorm(Z, lower.tail = FALSE)
  reject <- if (first) abs(Z) > critical else Z > critical
  normalization <- if (first) m / target else m * (m - 1) / (target * (target - 1))
  data.frame(stage = setting$stage, setting_id = setting$id,
             replication = task$replication, rng_group = setting$rng_group,
             n = setting$n, n1 = setting$n1, n0 = setting$n - setting$n1,
             p = if (first) 1L else cfg$p, rho = if (first) 0 else cfg$rho,
             bit_s = cfg$s_multiplier * log(setting$n),
             delta0 = delta0, Delta = delta0 / sqrt(setting$n1),
             mean_shift = if (first) cfg$first_mean_shift else cfg$mean_shift,
             signal_dimensions = if (first) 1L else cfg$signal_dimensions,
             n_signal_cases = signal_count, method = method,
             statistic = names(T_value), n0_target = target, n0_actual = m,
             sampling_probability = target / (setting$n - setting$n1),
             normalization_factor = normalization,
             T = unname(T_value), scaled_T = unname(scale * T_value),
             variance_scaled_T = unname(variance), pooled_variance = sigma2,
             Z = unname(Z), p_value = unname(p_value), alpha = cfg$alpha,
             critical_Z = critical, critical_T = unname(critical * sqrt(variance) / scale),
             reject_05 = as.integer(reject), worker_pid = Sys.getpid(),
             status = if (!first && m < 2L) "no_control_pairs" else "ok",
             row.names = NULL, check.names = FALSE)
}

# Evaluate first-order tests across local alternatives.
lp_first_once <- function(task, cfg, setting) {
  lp_set_seed(task$seed)
  delta0_values <- cfg$first_delta0_values
  a <- setting$n1
  b <- setting$n - a
  rules <- lp_first_bit_settings(setting$n, a, cfg)
  X0 <- rnorm(b)
  base_cases <- rnorm(a)
  mixture_u <- runif(a)
  keep <- outer(runif(b), rules$inclusion_probability, "<")
  colnames(keep) <- rules$method
  sorted0 <- sort(X0)
  sorted_sub <- lapply(seq_len(nrow(rules)), function(k) sort(X0[keep[, k]]))
  sum0 <- sum(X0)
  sumsq0 <- sum(X0^2)
  sum_sub <- vapply(seq_len(nrow(rules)), function(k) sum(X0[keep[, k]]), numeric(1))
  records <- list()
  for (j in seq_along(delta0_values)) {
    delta0 <- delta0_values[j]
    shifted <- mixture_u < delta0 / sqrt(a)
    X1 <- base_cases + cfg$first_mean_shift * shifted
    sigma2 <- (sumsq0 + sum(X1^2) - (sum0 + sum(X1))^2 / setting$n) / (setting$n - 1)
    TR <- lp_first_stat(X1, sum0, sorted0, b)
    VR <- lp_first_variance(a, b, b, sigma2, FALSE)
    record <- lp_record(TR, VR, setting, cfg, task, "RIT", delta0,
                         sum(shifted), b, b, sigma2)
    record$bit_s <- NA_real_
    records[[length(records) + 1L]] <- record
    for (k in seq_len(nrow(rules))) {
      m <- length(sorted_sub[[k]]); target <- rules$n0_target[k]
      TB <- lp_first_stat(X1, sum_sub[k], sorted_sub[[k]], target)
      VB <- lp_first_variance(a, b, target, sigma2, TRUE)
      record <- lp_record(TB, VB, setting, cfg, task, rules$method[k], delta0,
                           sum(shifted), m, target, sigma2)
      record$bit_s <- rules$s[k]
      records[[length(records) + 1L]] <- record
    }
  }
  do.call(rbind, records)
}

lp_first_bit_settings <- function(n, n1, cfg) {
  s <- c(cfg$first_s_fixed, cfg$s_multiplier * log(n))
  method <- c(paste0("BIT_s", cfg$first_s_fixed), "BIT_2logn")
  target <- s * n1
  if (any(!is.finite(s) | s < 1 | target <= 1 | target >= n - n1) ||
      anyDuplicated(method)) stop("First-order BIT requires s >= 1 and 1 < s*n1 < n-n1.")
  data.frame(method = method, s = s, n0_target = target,
             inclusion_probability = target / (n - n1))
}

lp_bit_settings <- function(n, n1, cfg) {
  s <- c(cfg$second_s_fixed, cfg$s_multiplier * log(n))
  method <- c(paste0("BIT_s", cfg$second_s_fixed), "BIT_2logn")
  target <- s * n1
  if (any(!is.finite(s) | s < 1 | target <= 1 | target >= n - n1) ||
      anyDuplicated(method)) stop("Second-order BIT requires s >= 1 and 1 < s*n1 < n-n1.")
  data.frame(method = method, s = s, n0_target = target,
             inclusion_probability = target / (n - n1))
}

lp_within_many <- function(X, block_size, keep) {

  n <- nrow(X); metrics <- c("dcov", "IPcov")
  total <- setNames(numeric(2L), metrics)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), metrics))
  starts <- seq.int(1L, n, by = block_size)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      distances <- lp_distances(X[i, , drop = FALSE], X[j, , drop = FALSE])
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

lp_cross_many <- function(X0, X1, keep, block_size) {
  total <- c(dcov = 0, IPcov = 0)
  selected <- matrix(0, ncol(keep), 2L, dimnames = list(colnames(keep), names(total)))
  for (i0 in seq.int(1L, nrow(X0), by = block_size)) {
    i <- seq.int(i0, min(nrow(X0), i0 + block_size - 1L))
    for (j0 in seq.int(1L, nrow(X1), by = block_size)) {
      j <- seq.int(j0, min(nrow(X1), j0 + block_size - 1L))
      distances <- lp_distances(X0[i, , drop = FALSE], X1[j, , drop = FALSE])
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

# Evaluate second-order tests across local alternatives.
lp_second_once <- function(task, cfg, setting) {
  lp_set_seed(task$seed)
  delta0_values <- cfg$second_delta0_values
  a <- setting$n1; b <- setting$n - a
  rules <- lp_bit_settings(setting$n, a, cfg)
  X0 <- lp_generate_X(b, cfg$p, cfg$rho)
  base_cases <- lp_generate_X(a, cfg$p, cfg$rho)
  mixture_u <- runif(a)
  keep <- outer(runif(b), rules$inclusion_probability, "<")
  colnames(keep) <- rules$method
  controls <- lp_within_many(X0, cfg$block_size, keep)
  records <- list()
  for (j in seq_along(delta0_values)) {
    delta0 <- delta0_values[j]
    shifted <- mixture_u < delta0 / sqrt(a)
    X1 <- base_cases
    X1[shifted, seq_len(cfg$signal_dimensions)] <-
      X1[shifted, seq_len(cfg$signal_dimensions), drop = FALSE] + cfg$mean_shift
    cases <- lp_within(X1, cfg$block_size)$total
    cross <- lp_cross_many(X0, X1, keep, cfg$block_size)
    TR <- lp_second_stat(cases, controls$total, cross$total, a, b, b)
    record <- lp_record(TR, setting$variance_RIT, setting, cfg, task,
                         "RIT", delta0, sum(shifted), b, b)
    record$bit_s <- NA_real_
    records[[length(records) + 1L]] <- record
    for (k in seq_len(nrow(rules))) {
      m <- sum(keep[, k]); target <- rules$n0_target[k]
      TB <- lp_second_stat(cases, controls$selected[k, ], cross$selected[k, ], a, m, target)
      record <- lp_record(TB, lp_second_variance(a, b, target, setting$xi02), setting,
                           cfg, task, rules$method[k], delta0, sum(shifted), m, target)
      record$bit_s <- rules$s[k]
      records[[length(records) + 1L]] <- record
    }
  }
  do.call(rbind, records)
}

lp_run_batch <- function(cl, seeds, fun, cfg, setting, checkpoint, label) {
  total <- length(seeds)
  saved <- if (file.exists(checkpoint)) readRDS(checkpoint) else
    list(done = 0L, raw = NULL, elapsed = 0)
  if (saved$done > total) stop("The number of saved replications exceeds T_sim. Restore T_sim or choose a new output_dir.")
  previous_done <- saved$done
  previous_elapsed <- saved$elapsed
  start <- proc.time()[["elapsed"]]
  lp_progress(label, saved$done, total, 0, 0)
  while (saved$done < total) {
    index <- seq.int(saved$done + 1L, min(total, saved$done + cfg$progress_batch))
    tasks <- lapply(index, function(i) list(replication = i, seed = seeds[[i]]))
    part <- if (is.null(setting)) {
      parallel::parLapplyLB(cl, tasks, fun, cfg = cfg)
    } else {
      parallel::parLapplyLB(cl, tasks, fun, cfg = cfg, setting = setting)
    }
    saved$raw <- rbind(saved$raw, do.call(rbind, part))
    saved$done <- max(index)
    elapsed <- proc.time()[["elapsed"]] - start
    saved$elapsed <- previous_elapsed + elapsed
    saveRDS(saved, checkpoint, compress = FALSE)
    lp_progress(label, saved$done, total, elapsed, saved$done - previous_done)
  }
  cat("\n")
  saved
}

lp_summarize <- function(raw) {
  groups <- split(seq_len(nrow(raw)), interaction(raw$setting_id, raw$delta0,
                                                raw$statistic, raw$method, drop = TRUE))
  result <- lapply(groups, function(index) {
    z <- raw[index, , drop = FALSE]
    ans <- z[1L, c("stage", "setting_id", "n", "n1", "p", "rho", "bit_s", "delta0",
                   "Delta", "mean_shift", "signal_dimensions", "method", "statistic",
                   "alpha", "critical_Z", "n0_target")]
    ans$n_rep <- nrow(z)
    ans$n_reject <- sum(z$reject_05)
    ans$power_05 <- mean(z$reject_05)
    ans$MCSE <- sqrt(ans$power_05 * (1 - ans$power_05) / ans$n_rep)
    ans$mean_n0_actual <- mean(z$n0_actual)
    ans$mean_signal_cases <- mean(z$n_signal_cases)
    ans
  })
  result <- do.call(rbind, result)
  result <- result[order(result$statistic, result$n1, result$delta0,
                         match(result$method, c("RIT", "BIT", "BIT_s5", "BIT_s10", "BIT_s15", "BIT_2logn"))), ]
  rownames(result) <- NULL
  result
}

# Compare BIT and RIT rejection decisions on the same samples.
lp_paired_summary <- function(raw) {
  groups <- split(seq_len(nrow(raw)), interaction(raw$setting_id, raw$delta0,
                                                raw$statistic, drop = TRUE))
  result <- lapply(groups, function(index) {
    z <- raw[index, , drop = FALSE]
    R <- z[z$method == "RIT", c("replication", "reject_05")]
    do.call(rbind, lapply(setdiff(unique(z$method), "RIT"), function(method) {
      B <- z[z$method == method, c("replication", "reject_05")]
      pair <- merge(R, B, by = "replication", suffixes = c("_RIT", "_BIT"))
      stopifnot(nrow(pair) == nrow(R), !anyDuplicated(pair$replication))
      difference <- pair$reject_05_BIT - pair$reject_05_RIT
      ans <- z[1L, c("stage", "n", "n1", "delta0", "Delta", "statistic")]
      ans$method <- method
      ans$bit_s <- z$bit_s[match(method, z$method)]
      ans$n_rep <- nrow(pair)
      ans$power_BIT_minus_RIT <- mean(difference)
      ans$paired_MCSE <- sd(difference) / sqrt(nrow(pair))
      ans$n_RIT_only <- sum(difference == -1)
      ans$n_BIT_only <- sum(difference == 1)
      ans
    }))
  })
  result <- do.call(rbind, result); rownames(result) <- NULL
  result[order(result$statistic, result$n1, result$n, result$delta0, result$method), ]
}
lp_power_table <- function(summary, statistic, delta0_values) {
  z <- summary[summary$statistic == statistic, , drop = FALSE]
  if (any(grepl("^BIT_", z$method))) {
    result <- unique(z[, c("n", "n1", "delta0")])
    result <- result[order(result$n1, result$n, result$delta0), ]
    fixed <- unique(z$method[grepl("^BIT_s", z$method)])
    fixed <- fixed[order(as.numeric(sub("^BIT_s", "", fixed)))]
    for (method in c("RIT", fixed, "BIT_2logn")) result[[method]] <- vapply(seq_len(nrow(result)), function(i) {
      value <- z$power_05[z$n == result$n[i] & z$n1 == result$n1[i] &
                           z$delta0 == result$delta0[i] & z$method == method]
      if (length(value) != 1L) stop("A method is missing or duplicated in the local power summary.")
      value
    }, numeric(1))
    rownames(result) <- NULL
    return(result)
  }
  result <- unique(z[, c("n", "n1")])
  result <- result[order(result$n), , drop = FALSE]
  rownames(result) <- NULL
  for (delta0 in delta0_values) {
    result[[paste0("delta0=", delta0)]] <- vapply(seq_len(nrow(result)), function(i) {
      cell <- z[z$n == result$n[i] & z$n1 == result$n1[i] & z$delta0 == delta0, ]
      sprintf("%.4f / %.4f", cell$power_05[cell$method == "RIT"],
              cell$power_05[cell$method == "BIT"])
    }, character(1))
  }
  result
}

# Compare local power under mixture alternatives.
run_study3 <- function(cfg = study3_config) {
  settings <- rbind(transform(cfg$first_settings, stage = "first"),
                    transform(cfg$second_settings, stage = "second"))
  stopifnot(length(cfg$run_stages) > 0L, all(cfg$run_stages %in% c("first", "second")))
  settings$id <- seq_len(nrow(settings))
  settings$rng_group <- settings$id + 1L
  settings$n0 <- settings$n - settings$n1
  settings$bit_s <- cfg$s_multiplier * log(settings$n)
  settings$n0_target <- settings$bit_s * settings$n1
  settings$case_fraction <- settings$n1 / settings$n
  settings$control_sampling_probability <- settings$n0_target / settings$n0
  stopifnot(cfg$T_sim >= 2L, cfg$num_cores >= 1L, cfg$progress_batch >= 1L,
            cfg$block_size >= 1L, cfg$n_calibration >= 4L, cfg$T_calibration >= 2L,
            cfg$p >= cfg$signal_dimensions, cfg$signal_dimensions >= 1L,
            abs(cfg$rho) < 1, cfg$alpha > 0, cfg$alpha < 1,
            all(settings$n1 >= 2L), all(settings$n0 >= 2L),
            length(cfg$first_delta0_values) > 0L, length(cfg$second_delta0_values) > 0L,
            all(is.finite(cfg$first_delta0_values)), all(is.finite(cfg$second_delta0_values)),
            all(cfg$first_delta0_values > 0), all(cfg$second_delta0_values > 0),
            !anyDuplicated(cfg$first_delta0_values), !anyDuplicated(cfg$second_delta0_values),
            max(cfg$first_delta0_values) <= sqrt(min(cfg$first_settings$n1)),
            max(cfg$second_delta0_values) <= sqrt(min(cfg$second_settings$n1)),
            all(settings$n0_target > 1), all(settings$bit_s >= 1), all(settings$n0_target < settings$n0),
            !anyDuplicated(cfg$first_settings), !anyDuplicated(cfg$second_settings))

  first_bit <- settings[settings$stage == "first", ]
  first_bit_rules <- do.call(rbind, lapply(seq_len(nrow(first_bit)), function(i) {
    z <- first_bit[i, ]
    cbind(data.frame(n = z$n, n1 = z$n1), lp_first_bit_settings(z$n, z$n1, cfg))
  }))
  second_bit <- settings[settings$stage == "second", ]
  bit_rules <- do.call(rbind, lapply(seq_len(nrow(second_bit)), function(i) {
    z <- second_bit[i, ]
    cbind(data.frame(n = z$n, n1 = z$n1), lp_bit_settings(z$n, z$n1, cfg))
  }))
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint_dir <- file.path(cfg$output_dir, "checkpoints")
  dir.create(checkpoint_dir, showWarnings = FALSE)
  worker_functions <- c("lp_set_seed", "lp_generate_X", "lp_distances", "lp_within",
                        "lp_cross", "lp_xi_once", "lp_second_stat", "lp_second_variance",
                        "lp_kendall_sum", "lp_first_stat", "lp_first_variance", "lp_record",
                        "lp_first_once", "lp_first_bit_settings", "lp_second_once",
                        "lp_bit_settings", "lp_within_many", "lp_cross_many")
  signature_config <- cfg[setdiff(names(cfg), c("T_sim", "num_cores", "progress_batch", "output_dir", "run_stages"))]
  signature_functions <- lapply(c(worker_functions, "lp_group_seeds", "lp_rep_seeds"),
                                 function(nm) deparse(body(get(nm, envir = environment(run_study3)))))
  signature <- list(config = signature_config, functions = signature_functions,
                    R_version = paste(R.version$major, R.version$minor, sep = "."))
  manifest <- file.path(checkpoint_dir, "signature.rds")
  if (file.exists(manifest)) {
    if (!identical(readRDS(manifest), signature)) {
      stop("The model, calibration, functions or R version differ from the saved run. Choose a new output_dir.")
    }
  } else saveRDS(signature, manifest)
  saveRDS(cfg, file.path(cfg$output_dir, "config_used.rds"))
  capture.output(dput(cfg), file = file.path(cfg$output_dir, "config_used.txt"))
  write.csv(settings, file.path(cfg$output_dir, "sample_size_settings.csv"), row.names = FALSE)
  write.csv(first_bit_rules, file.path(cfg$output_dir, "first_order_bit_settings.csv"), row.names = FALSE)
  write.csv(bit_rules, file.path(cfg$output_dir, "second_order_bit_settings.csv"), row.names = FALSE)

  roots <- lp_group_seeds(cfg$seed, nrow(settings) + 1L)
  seed_bank <- lapply(seq_along(roots), function(i) {
    lp_rep_seeds(roots[[i]], if (i == 1L) cfg$T_calibration else cfg$T_sim)
  })
  saveRDS(seed_bank, file.path(cfg$output_dir, "replication_seeds.rds"))

  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
  cat(sprintf("Using %d R workers with one thread each.\n", cfg$num_cores))
  cat(sprintf("Running %d replications per cell to estimate unadjusted power at alpha = %.2f.\n",
              cfg$T_sim, cfg$alpha))
  cat("First-order delta0 =  ", paste(cfg$first_delta0_values, collapse = ", "), "\n", sep = "")
  cat("Second-order delta0 =  ", paste(cfg$second_delta0_values, collapse = ", "), "\n", sep = "")
  cat("First-order two-sided critical value =  ", qnorm(1 - cfg$alpha / 2),
      ". Second-order upper-tail critical value =  ", qnorm(1 - cfg$alpha), ".\n", sep = "")
  cl <- parallel::makePSOCKcluster(cfg$num_cores, outfile = file.path(cfg$output_dir, "workers.log"))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, worker_functions, envir = environment(run_study3))
  invisible(parallel::clusterEvalQ(cl, {
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
      RhpcBLASctl::blas_set_num_threads(1L)
      RhpcBLASctl::omp_set_num_threads(1L)
    }
    NULL
  }))

  cat("\nCalibrating xi independently for second-order standardization only. This step does not estimate test size.\n")
  calibration <- lp_run_batch(cl, seed_bank[[1L]], lp_xi_once, cfg, NULL,
                              file.path(checkpoint_dir, "xi.rds"), "xi calibration")
  xi02 <- colMeans(calibration$raw[, c("dcov", "IPcov")])
  if (any(!is.finite(xi02)) || any(xi02 <= 0)) stop("The xi calibration did not yield a finite, positive variance estimate.")
  xi_table <- data.frame(statistic = names(xi02), p = cfg$p, rho = cfg$rho,
                         n_calibration = cfg$n_calibration, T_calibration = cfg$T_calibration,
                         xi02 = unname(xi02), xi11 = unname(xi02 / 4), xi20 = unname(xi02),
                         xi_MCSE = unname(vapply(calibration$raw[, names(xi02)], sd, numeric(1)) /
                                             sqrt(cfg$T_calibration)))
  write.csv(xi_table, file.path(cfg$output_dir, "xi_calibration.csv"), row.names = FALSE)
  write.csv(calibration$raw, file.path(cfg$output_dir, "xi_replications.csv"), row.names = FALSE)

  records <- vector("list", nrow(settings))
  timing <- settings[, c("id", "stage", "n", "n1")]
  timing$completed_replications <- cfg$T_sim
  timing$wall_seconds <- NA_real_
  for (g in which(settings$stage %in% cfg$run_stages)) {
    setting <- as.list(settings[g, ])
    if (setting$stage == "second") {
      setting$variance_RIT <- lp_second_variance(setting$n1, setting$n0, setting$n0, xi02)
      setting$xi02 <- xi02
    }
    cat(sprintf("\nSetting %d/%d, %s-order tests, n=%d, n1=%d, s=%.4f\n",
                g, nrow(settings), setting$stage, setting$n, setting$n1, setting$bit_s))
    delta0_values <- if (setting$stage == "first") cfg$first_delta0_values else cfg$second_delta0_values
    cat(sprintf("Each replication covers %d values of delta0, both statistics and both methods.\n", length(delta0_values)))
    cat("BIT uses s = 5, 10, 15, 2*log(n). RIT is computed once per statistic.\n")
    fun <- if (setting$stage == "first") lp_first_once else lp_second_once
    saved <- lp_run_batch(cl, seed_bank[[setting$rng_group]], fun, cfg, setting,
                          file.path(checkpoint_dir, sprintf("setting_%02d.rds", g)),
                          paste0(setting$stage, " n=", setting$n, " n1=", setting$n1))
    records[[g]] <- saved$raw
    timing$wall_seconds[g] <- saved$elapsed
    print(lp_summarize(saved$raw)[, c("statistic", "delta0", "method", "n_rep", "power_05")],
          row.names = FALSE, digits = 5)
  }

  raw <- do.call(rbind, records)
  results <- list()
  for (stage in c("first", "second")) {
    stage_raw <- raw[raw$stage == stage, , drop = FALSE]
    if (!nrow(stage_raw)) next
    summary <- lp_summarize(stage_raw)
    write.csv(stage_raw, file.path(cfg$output_dir, paste0(stage, "_order_replications.csv")),
              row.names = FALSE)
    write.csv(summary, file.path(cfg$output_dir, paste0(stage, "_order_power.csv")), row.names = FALSE)
    results[[stage]] <- summary
  }
  paired <- lp_paired_summary(raw)
  write.csv(paired, file.path(cfg$output_dir, "paired_power_differences.csv"), row.names = FALSE)
  timing <- timing[settings$stage %in% cfg$run_stages, , drop = FALSE]
  write.csv(timing, file.path(cfg$output_dir, "simulation_times.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(cfg$output_dir, "sessionInfo.txt"))
  tables <- list()
  for (metric in c("Pearson", "Kendall", "dcov", "IPcov")) {
    summary <- if (metric %in% c("Pearson", "Kendall")) results$first else results$second
    if (is.null(summary) || !nrow(summary)) next
    delta0_values <- if (metric %in% c("Pearson", "Kendall")) cfg$first_delta0_values else cfg$second_delta0_values
    tables[[metric]] <- lp_power_table(summary, metric, delta0_values)
    write.csv(tables[[metric]], file.path(cfg$output_dir, paste0("table_", metric, ".csv")),
              row.names = FALSE)
    cat("\n", metric, " results appear in separate columns for RIT and each BIT setting at alpha =  ", cfg$alpha, "\n", sep = "")
    print(tables[[metric]], row.names = FALSE)
  }
  cat("\nDone. Results saved in ", normalizePath(cfg$output_dir, winslash = "/"), "\n", sep = "")
  invisible(list(first = results$first, second = results$second, tables = tables,
                 paired = paired, xi = xi_table, settings = settings, timing = timing))
}

if (!isTRUE(getOption("study3.functions_only", FALSE))) {
  study3_results <- run_study3(study3_config)
  df_first <- study3_results$first
  df_second <- study3_results$second
  power_tables <- study3_results$tables
}
