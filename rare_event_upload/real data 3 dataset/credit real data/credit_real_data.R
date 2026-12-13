data_file <- "cs-training.csv"
seed <- 20261211L
B <- 200L
alpha <- 0.05
workers <- 18L
block_size <- 1024L
show_progress <- TRUE
folder <- dirname(data_file)

groups <- list(
  `Repayment ability` = c("RevolvingUtilizationOfUnsecuredLines", "MonthlyIncome",
                         "DebtRatio", "NumberOfDependents"),
  `Credit history` = c("NumberOfTime30-59DaysPastDueNotWorse",
                      "NumberOfTime60-89DaysPastDueNotWorse", "NumberOfTimes90DaysLate"),
  `Property status` = c("NumberOfOpenCreditLinesAndLoans", "NumberRealEstateLoansOrLines", "age")
)

# Compute pairwise distances for the selected kernel.
kernel_distance <- function(A, C, kernel) {
  if (kernel == "IPcov") {
    A <- cbind(1, A) / sqrt(1 + rowSums(A * A))
    C <- cbind(1, C) / sqrt(1 + rowSums(C * C))
  }
  D <- matrix(0, nrow(A), nrow(C))
  for (j in seq_len(ncol(A))) D <- D + outer(A[, j], C[, j], "-")^2
  D <- sqrt(D)
  if (kernel == "IPcov") D[] <- 2 * asin(pmin(1, D / 2))
  D
}

distance_job <- function(job) {
  D <- kernel_distance(job$A, job$C, job$kernel)
  if (job$diagonal) diag(D) <- 0
  D_control <- D %*% (1 - job$YC)
  D_case <- D %*% job$YC
  control_pairs <- colSums((1 - job$YA) * D_control)
  cross_pairs <- colSums((1 - job$YA) * D_case)
  case_pairs <- colSums(job$YA * D_case)
  if (!job$diagonal) {
    control_pairs <- 2 * control_pairs
    cross_pairs <- cross_pairs + colSums(job$YA * D_control)
    case_pairs <- 2 * case_pairs
  }
  c(control_pairs, cross_pairs, case_pairs)
}

make_progress <- function(total) {
  start <- proc.time()[["elapsed"]]; done <- 0; last <- -Inf
  time_text <- function(x) {
    if (!is.finite(x)) return("--:--:--")
    x <- ceiling(max(0, x))
    sprintf("%02.0f:%02.0f:%02.0f", x %/% 3600, (x %/% 60) %% 60, x %% 60)
  }
  function(work = 0) {
    done <<- done + work
    elapsed <- max(0, proc.time()[["elapsed"]] - start)
    if (done < total && elapsed - last < 0.5) return(invisible(NULL))
    last <<- elapsed
    f <- min(1, done / total); filled <- floor(24 * f)
    eta <- if (done > 0) elapsed * max(0, total - done) / done else Inf
    line <- sprintf("[%s%s] %5.1f%% | elapsed %s | ETA %s",
                    strrep("=", filled), strrep(" ", 24 - filled),
                    floor(1000 * f) / 10, time_text(elapsed), time_text(eta))
    cat(sprintf("\r%-78s", line)); flush.console()
    invisible(NULL)
  }
}

# Compute test statistics for the supplied label assignments.
blocked_statistics <- function(G, labels, M, q, m, kernel, cl = NULL) {
  if (M < 2L) return(rep(0, ncol(labels)))
  nw <- if (is.null(cl)) 1L else length(cl)
  bs <- min(block_size, max(32L, ceiling(nrow(G) / sqrt(2 * nw))))
  blocks <- split(seq_len(nrow(G)), (seq_len(nrow(G)) - 1L) %/% bs)
  sizes <- lengths(blocks)
  pairs <- do.call(rbind, lapply(seq_along(blocks), function(i) cbind(i = i, j = seq_len(i))))
  pieces <- matrix(0, nrow(pairs), 3L * ncol(labels))
  if (show_progress) {
    progress <- make_progress((as.double(nrow(G))^2 + sum(sizes^2)) / 2)
    on.exit(cat("\n"), add = TRUE)
    progress(0)
  }
  batches <- split(seq_len(nrow(pairs)), (seq_len(nrow(pairs)) - 1L) %/% nw)
  for (ids in batches) {
    jobs <- lapply(ids, function(k) {
      a <- blocks[[pairs[k, 1]]]; c <- blocks[[pairs[k, 2]]]
      list(A = G[a, , drop = FALSE], C = G[c, , drop = FALSE],
           YA = labels[a, , drop = FALSE], YC = labels[c, , drop = FALSE],
           kernel = kernel, diagonal = pairs[k, 1] == pairs[k, 2])
    })
    values <- if (is.null(cl)) lapply(jobs, distance_job) else
      parallel::parLapplyLB(cl, jobs, "distance_job", chunk.size = 1L)
    pieces[ids, ] <- do.call(rbind, values)
    if (show_progress) progress(sum(sizes[pairs[ids, 1]] * sizes[pairs[ids, 2]]))
  }
  sums <- colSums(pieces); k <- ncol(labels)
  control_pairs <- sums[seq_len(k)]
  cross_pairs <- sums[k + seq_len(k)]
  case_pairs <- sums[2L * k + seq_len(k)]
  T <- 4 * cross_pairs / (M * q) - 2 * control_pairs / (M * (M - 1)) -
    2 * case_pairs / (q * (q - 1))
  T * M * (M - 1) / (m * (m - 1))
}

# Use permutations to determine the critical value and p-value.
empirical_test <- function(observed, null, level) {
  tol <- 64 * .Machine$double.eps * max(1, abs(c(observed, null)))
  p <- (1 + sum(null >= observed - tol)) / (length(null) + 1)
  rank <- ceiling((length(null) + 1) * (1 - level))
  critical <- if (rank > length(null)) Inf else sort(null)[rank]
  list(p = p, critical = critical, reject = p <= level)
}

start_workers <- function() {
  vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  previous <- Sys.getenv(vars, unset = NA_character_)
  on.exit({
    Sys.unsetenv(vars[is.na(previous)])
    if (any(!is.na(previous))) do.call(Sys.setenv, as.list(previous[!is.na(previous)]))
  })
  do.call(Sys.setenv, as.list(setNames(rep("1", length(vars)), vars)))
  parallel::makePSOCKcluster(workers, useXDR = FALSE, rscript_args = "--vanilla")
}

cat("Reading cs-training.csv and applying the original cleaning rules ...\n"); flush.console()
raw <- read.csv(data_file, check.names = FALSE, colClasses = "numeric")
complete_rows <- which(complete.cases(raw))
d <- raw[complete_rows, ]
keep <- with(d, age >= 18 & age <= 100 & RevolvingUtilizationOfUnsecuredLines <= 10 &
               DebtRatio <= 10 & MonthlyIncome <= 500000 & NumberRealEstateLoansOrLines <= 20 &
               NumberOfOpenCreditLinesAndLoans <= 20 & NumberOfTimes90DaysLate <= 50 &
               NumberOfDependents <= 10) &
        d[["NumberOfTime30-59DaysPastDueNotWorse"]] <= 50 &
        d[["NumberOfTime60-89DaysPastDueNotWorse"]] <= 50
kept_rows <- complete_rows[keep]; d <- d[keep, ]
Y <- as.integer(d$SeriousDlqin2yrs)
feature_names <- unlist(groups, use.names = FALSE)
X_raw <- as.matrix(d[, feature_names])
sd_X <- apply(X_raw, 2, sd)
X <- scale(X_raw, scale = replace(sd_X, sd_X == 0, 1))
n <- length(Y); n1 <- sum(Y); n0 <- n - n1
cat(sprintf("Credit: raw=%d; complete=%d; final=%d; Y=1:%d; Y=0:%d; p=%d\n",
            nrow(raw), length(complete_rows), n, n1, n0, ncol(X)))

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
controls <- which(Y == 0L); cases <- which(Y == 1L)
s_grid <- c(`5` = 5, `10` = 10, `15` = 15, `2lnn` = 2 * log(n))
availability <- data.frame(s_label = names(s_grid), s = unname(s_grid),
                           target_controls = floor(s_grid * n1),
                           available = floor(s_grid * n1) < n0)
availability$reason <- ifelse(availability$available, "", "floor(s*n1) >= n0")
plans <- list(RIT = list(index = seq_len(n), m = n0, s = Inf))
for (k in which(availability$available)) {
  set.seed(seed + 100L + k)
  m <- floor(s_grid[k] * n1)
  selected <- controls[rbinom(n0, 1L, m / n0) == 1L]
  plans[[names(s_grid)[k]]] <- list(index = c(selected, cases), m = m, s = unname(s_grid[k]))
}
print(availability, row.names = FALSE)

out <- file.path(folder, "results", paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid()))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(availability, file.path(out, "method_availability.csv"), row.names = FALSE)
run_details <- list(seed = seed, permutations = B, alpha = alpha, workers = workers,
                    block_size = block_size, calibration = "conditional label permutation",
                    implementation = "individual observations; ordinary blocked pairwise sums",
                    data_md5 = unname(tools::md5sum(data_file)), n_raw = nrow(raw),
                    n_complete = length(complete_rows), n = n, n1 = n1, n0 = n0,
                    kept_rows = kept_rows, original_ids = d[[1]], groups = groups,
                    center = attr(X, "scaled:center"), scale = attr(X, "scaled:scale"),
                    plans = plans, session = sessionInfo())
rm(raw, d); invisible(gc())

# Compare RIT and BIT for the three Credit feature groups.
run_analysis <- function() {
  cat("Starting", workers, "parallel R workers ...\n"); flush.console()
  t0 <- proc.time()[["elapsed"]]
  cl <- start_workers()
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("kernel_distance", "distance_job"), envir = environment(distance_job))
  run_details$parallel_setup_seconds <- proc.time()[["elapsed"]] - t0
  saveRDS(run_details, file.path(out, "run_details.rds"))
  results <- null_results <- list()
  total_tasks <- length(plans) * length(groups) * 2L
  for (method_id in seq_along(plans)) {
    label <- names(plans)[method_id]; plan <- plans[[method_id]]
    index <- plan$index; N <- length(index); M <- N - n1
    method_name <- if (label == "RIT") "RIT" else paste0("BIT s=", label)
    t0 <- proc.time()[["elapsed"]]
    set.seed(seed + 1000L + method_id)
    perm_cases <- replicate(B, sample.int(N, n1, replace = FALSE))
    observed_labels <- matrix(Y[index], ncol = 1L)
    permuted_labels <- matrix(0L, N, B)
    for (b in seq_len(B)) permuted_labels[perm_cases[, b], b] <- 1L
    permutation_setup_seconds <- proc.time()[["elapsed"]] - t0
    saveRDS(list(seed = seed + 1000L + method_id, selected_rows = index,
                 case_positions = perm_cases, seconds = permutation_setup_seconds),
            file.path(out, paste0("permutations_", label, ".rds")))
    for (group in names(groups)) {
      t0 <- proc.time()[["elapsed"]]
      cols <- groups[[group]]
      G <- X[index, cols, drop = FALSE]
      group_setup_seconds <- proc.time()[["elapsed"]] - t0
      cat(sprintf("\n%s | %s: %d sample rows, %d features\n", method_name, group, nrow(G), ncol(G)))
      for (kernel in c("dcov", "IPcov")) {
        cat(sprintf("\n[%d/%d] %s | %s | %s | observed statistic\n",
                    length(results) + 1L, total_tasks, method_name, group, kernel))
        t0 <- proc.time()[["elapsed"]]
        T <- blocked_statistics(G, observed_labels, M, n1, plan$m, kernel, cl)[1]
        statistic_seconds <- proc.time()[["elapsed"]] - t0
        cat("Calibrating", B, "label permutations together ...\n")
        t0 <- proc.time()[["elapsed"]]
        T_null <- blocked_statistics(G, permuted_labels, M, n1, plan$m, kernel, cl)
        test <- empirical_test(T, T_null, alpha)
        test01 <- empirical_test(T, T_null, 0.01)
        calibration_seconds <- proc.time()[["elapsed"]] - t0
        results[[length(results) + 1L]] <- data.frame(
          group = group, p = length(cols), kernel = kernel,
          method = if (label == "RIT") "RIT" else "BIT", s_label = label, s = plan$s,
          n = n, n1 = n1, n0 = n0, target_controls = plan$m, actual_controls = M,
          sample_rows = nrow(G), T = T, n1_T = n1 * T,
          permutations = B, alpha = alpha, critical_value = test$critical,
          empirical_p = test$p, reject = test$reject,
          critical_value_01 = test01$critical, reject_01 = test01$reject,
          statistic_seconds = statistic_seconds, calibration_seconds = calibration_seconds,
          group_setup_seconds = group_setup_seconds, permutation_setup_seconds = permutation_setup_seconds,
          workers = workers)
        null_results[[length(null_results) + 1L]] <- data.frame(
          group = group, kernel = kernel, s_label = label, permutation = seq_len(B), T_null = T_null)
        write.csv(do.call(rbind, results), file.path(out, "test_results.csv"), row.names = FALSE)
        write.csv(do.call(rbind, null_results), file.path(out, "null_statistics.csv"), row.names = FALSE)
        cat(sprintf("T=%.8g | critical=%.8g | empirical p=%.6f | reject=%s\n",
                    T, test$critical, test$p, test$reject))
      }
      rm(G); invisible(gc())
    }
  }
  do.call(rbind, results)
}
results <- run_analysis()
print(results[, c("group", "kernel", "s_label", "T", "critical_value", "empirical_p", "reject", "reject_01")])
cat("Results:", out, "\n")
