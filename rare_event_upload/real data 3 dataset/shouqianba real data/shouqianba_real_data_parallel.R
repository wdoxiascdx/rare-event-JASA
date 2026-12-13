data_file <- "features_preprocessed.csv"
seed <- 20261211L
workers <- 18L
block_size <- 1024L
alpha <- 0.05
show_progress <- TRUE

group_names <- c(
  G1 = "Geographical distribution", G2 = "Industry and business characteristics", G3 = "Transaction and card usage scale",
  G4 = "Transaction activity and continuity", G5 = "Growth and stability",
  G6 = "Transaction timing and risk structure", G7 = "Business ratings"
)
group_fields <- list(
  G1 = c("PROVINCE", "CITY"),
  G2 = c("MERCHANTMCCCODE", "BSENTERTYPE", "MERENTITYMANAGEMENT", "MANMERSTATE",
         "POSNUM", "term_cnt_valid", "mer_limit", "old_customs",
         "protential_customs", "new_customs", "MCC_L1", "MCC_L2", "MCC_L3",
         "POS_TYPE", "MPOS_SEG"),
  G3 = c("MANRECMARPENAVETRAAMOINDRAN", "MANNOWTRETRAACOINDRAN",
         "MANNOWTRETRAAMOINDRAN", "amt_m", "cnt_m", "amt_mean_1", "amt_mean_3",
         "MANNOWTREMONTRAAMO", "MANNOWTREMONSIXAMO", "MANNOWTREMONSIXTRADENUM",
         "mer_3m_money_x", "mer_3m_count_x", "mer_3m_mean",
         "mer_12m_money", "mer_12m_count", "mer_12m_mean",
         "credit_debit_mean_m1", "credit_debit_mean_m3", "credit_debit_mean_m12",
         "cards_m", "cards_debit_m", "debit_amt_m", "debit_cnt_m",
         "cards_credit_m", "credit_amt_m", "credit_cnt_m",
         "amt_12m", "cnt_12m", "cards_debit_12m", "cards_credit_12m"),
  G4 = c("days_d", "days_12m", "trans_days_m1", "trans_days_m3", "trans_days_m12",
         "MANNOWSTATE", "TRADEMONTHCOUNTONEYEAR", "TRADEMONTHCOUNTONEYEAR.1",
         "max_no_trans_month", "max_no_trans_days_m1", "max_no_trans_days_m3",
         "max_no_trans_days_m12", "max_trans_length"),
  G5 = c("card_ratio", "cnt_ratio", "amt_ratio", "amt_1_3", "cnt_1_3",
         "amt_1_f3", "cnt_1_f3", "amt_3_12", "cnt_3_12", "cnt_1_12",
         "amt_mean_1_12", "amt_mean_3_12", "amt_1_12", "top5_m1",
         "single_card_m1", "single_card_m3", "single_card_m12",
         "high_low_m12", "high_low_m1", "high_low_m3"),
  G6 = c("nowork_amt_m1", "nowork_amt_m3", "nowork_amt_m12",
         "nowork_cnt_m1", "nowork_cnt_m3", "nowork_cnt_m12",
         "credit_amt_m1", "credit_amt_m3", "credit_amt_m12",
         "credit_cnt_m1", "credit_cnt_m3", "credit_cnt_m12",
         "risk_m1_x", "risk_m3", "risk_m12", "chao_m1_x", "chao_m3", "chao_m12", "back_m1_x"),
  G7 = c("PROFIT_LEVEL", "VALUE_LEVEL", "OPERATE_LEVEL", "COMPETE_LEVEL",
         "HONOUR_LEVEL", "RISK_LEVEL", "MER_LEVEL", "TRANS_LEVEL", "TIME_LEVLEL",
         "TREND_LEVEL", "STAY_LEVEL", "STABLE_LEVEL", "GROW_LEVEL")
)

# Assemble a feature group and any requested interactions.
build_group <- function(d, cols, interactions = FALSE) {
  z <- d[, cols, drop = FALSE]
  if (interactions) {
    pairs <- combn(cols, 2L)
    for (k in seq_len(ncol(pairs))) {
      a <- pairs[1L, k]; b <- pairs[2L, k]
      z[[paste(a, b, sep = " * ")]] <- z[[a]] * z[[b]]
    }
  }
  z <- z[, vapply(z, function(v) any(v != v[1L]), logical(1)), drop = FALSE]
  z <- z[, !duplicated(unname(as.list(z))), drop = FALSE]
  as.matrix(z)
}

# Compute pairwise distances for the selected kernel.
kernel_distance <- function(A, C, kernel) {
  if (kernel == "IPcov") {
    A <- cbind(1, A) / sqrt(1 + rowSums(A * A))
    C <- cbind(1, C) / sqrt(1 + rowSums(C * C))
  }
  norms <- outer(rowSums(A * A), rowSums(C * C), "+")
  D2 <- norms - 2 * tcrossprod(A, C)

  near <- D2 <= 64 * .Machine$double.eps * pmax(norms, 1)
  for (i in which(rowSums(near) > 0L)) {
    j <- which(near[i, ])
    delta <- sweep(C[j, , drop = FALSE], 2L, A[i, ], "-")
    D2[i, j] <- rowSums(delta * delta)
  }
  D <- sqrt(pmax(D2, 0))

  if (kernel == "IPcov") D[] <- 2 * asin(pmin(1, D / 2))
  D
}

# Estimate the variance component used to standardize the test.
estimate_xi02 <- function(G, I, J, kernel) {
  q <- length(I)
  D <- kernel_distance(G[I, , drop = FALSE], G[I, , drop = FALSE], kernel)
  C <- kernel_distance(G[I, , drop = FALSE], G[J, , drop = FALSE], kernel)
  diag(D) <- 0
  H <- 2 * (outer(rowMeans(C), rowMeans(C), "+") - D -
              2 * mean(C) + sum(D) / (q * (q - 1)))
  mean(H[upper.tri(H)]^2)
}

distance_job <- function(job) {
  D <- kernel_distance(job$A, job$C, job$kernel)
  if (job$diagonal) diag(D) <- 0
  D0 <- D %*% (1 - job$YC)
  D1 <- D %*% job$YC
  sums <- c(sum((1 - job$YA) * D0), sum((1 - job$YA) * D1), sum(job$YA * D1))
  if (!job$diagonal) sums <- c(2 * sums[1], sums[2] + sum(job$YA * D0), 2 * sums[3])
  sums
}

cached_distance_job <- function(A, YA, C, YC, kernel, diagonal) {
  t0 <- proc.time()
  if (!is.null(A)) {
    worker_A <<- A; worker_YA <<- YA
  }
  if (diagonal) { C <- worker_A; YC <- worker_YA }
  value <- distance_job(list(A = worker_A, C = C, YA = worker_YA, YC = YC,
                            kernel = kernel, diagonal = diagonal))
  dt <- proc.time() - t0
  c(value, unname(dt["elapsed"]), unname(dt["user.self"] + dt["sys.self"]))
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
    elapsed <- proc.time()[["elapsed"]] - start
    if (done < total && elapsed - last < 0.5) return(invisible(NULL))
    last <<- elapsed
    f <- min(1, done / total); filled <- floor(24 * f)
    eta <- if (done > 0) elapsed * max(0, total - done) / done else Inf
    cat(sprintf("\r[%s%s] %5.1f%% | elapsed %s | ETA %s   ",
                strrep("=", filled), strrep(" ", 24 - filled),
                floor(1000 * f) / 10, time_text(elapsed), time_text(eta)))
    flush.console()
  }
}

# Compute the RIT or BIT statistic for one feature group.
blocked_statistic <- function(G, Y, target, kernel, cl = NULL,
                              index = seq_len(nrow(G))) {
  start <- proc.time()[["elapsed"]]
  q <- sum(Y[index]); M <- length(index) - q
  nw <- if (is.null(cl)) 1L else length(cl)

  bs <- min(block_size, max(32L, ceiling(length(index) / sqrt(8 * nw))))
  blocks <- split(index, (seq_along(index) - 1L) %/% bs)
  sizes <- lengths(blocks)
  pairs <- do.call(rbind, lapply(seq_along(blocks), function(i) cbind(i, seq_len(i))))
  work <- as.double(sizes[pairs[, 1L]]) * sizes[pairs[, 2L]]
  nj <- nrow(pairs)
  values <- matrix(0, nj, 3L)
  activity <- data.frame(worker = seq_len(nw), jobs = 0L, busy_seconds = 0,
                         cpu_seconds = 0)
  if (show_progress) {
    progress <- make_progress(sum(work))
    on.exit(cat("\n"), add = TRUE); progress(0)
  }
  record <- function(k, node, value) {
    values[k, ] <<- value[1:3]
    activity$jobs[node] <<- activity$jobs[node] + 1L
    activity$busy_seconds[node] <<- activity$busy_seconds[node] + value[4L]
    activity$cpu_seconds[node] <<- activity$cpu_seconds[node] + value[5L]
    if (show_progress) progress(work[k])
  }
  if (is.null(cl)) {
    for (k in seq_len(nj)) {
      a <- blocks[[pairs[k, 1L]]]; c <- blocks[[pairs[k, 2L]]]
      t0 <- proc.time()
      v <- distance_job(list(A = G[a, , drop = FALSE], C = G[c, , drop = FALSE],
                            YA = Y[a], YC = Y[c], kernel = kernel,
                            diagonal = pairs[k, 1L] == pairs[k, 2L]))
      dt <- proc.time() - t0
      record(k, 1L, c(v, unname(dt["elapsed"]), unname(dt["user.self"] + dt["sys.self"])))
    }
  } else {

    queue <- order(work, decreasing = TRUE)
    cached_block <- integer(nw)
    submit <- function(node, k) {
      i <- pairs[k, 1L]; j <- pairs[k, 2L]
      a <- blocks[[i]]; c <- blocks[[j]]
      refresh <- cached_block[node] != i
      parallel:::sendCall(cl[[node]], "cached_distance_job",
                         list(A = if (refresh) G[a, , drop = FALSE] else NULL,
                              YA = if (refresh) Y[a] else NULL,
                              C = if (i == j) NULL else G[c, , drop = FALSE],
                              YC = if (i == j) NULL else Y[c],
                              kernel = kernel, diagonal = i == j),
                         tag = k)
      cached_block[node] <<- i
    }
    active <- min(nw, nj)
    for (node in seq_len(active)) submit(node, queue[node])
    next_job <- active + 1L
    for (completed in seq_len(nj)) {
      r <- parallel:::recvOneResult(cl)
      if (inherits(r$value, "try-error")) stop("Worker ", r$node, ": ", r$value)
      if (next_job <= nj) {
        submit(r$node, queue[next_job])
        next_job <- next_job + 1L
      }
      record(r$tag, r$node, r$value)
    }
  }

  sums <- colSums(values)
  T <- 4 * sums[2L] / (M * q) - 2 * sums[1L] / (M * (M - 1)) -
    2 * sums[3L] / (q * (q - 1))
  activity$elapsed_seconds <- proc.time()[["elapsed"]] - start
  activity$busy_fraction <- activity$busy_seconds / max(activity$elapsed_seconds[1L], .001)

  list(T = T * M * (M - 1) / (target * (target - 1)), activity = activity)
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

cat("Reading features_preprocessed.csv ...\n"); flush.console()
d <- read.csv(data_file, check.names = FALSE, colClasses = "numeric", fileEncoding = "UTF-8-BOM")
Y <- as.integer(d$Y)
d$Y <- NULL
d <- d[, !grepl("__missing$|=__MISSING__$", names(d)), drop = FALSE]
source_name <- sub("=.*$", "", names(d))
source_name <- sub("^(days_d|days_12m|amt_12m|cnt_12m|cards_debit_12m|cards_credit_12m)_[0-9]+$",
                   "\\1", source_name)
groups <- lapply(group_fields, function(fields) names(d)[source_name %in% fields])
stopifnot(length(Y) == nrow(d), all(Y %in% 0:1), !anyNA(d),
          setequal(unlist(groups, use.names = FALSE), names(d)))
n <- length(Y); n1 <- sum(Y); n0 <- n - n1
controls <- which(Y == 0L); cases <- which(Y == 1L)
cat(sprintf("n=%d; Y=1: %d; Y=0: %d; base features=%d\n", n, n1, n0, ncol(d)))

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed)
IJ <- sample.int(n, 2L * n1, replace = FALSE)
I <- IJ[seq_len(n1)]; J <- IJ[n1 + seq_len(n1)]
s_grid <- c(`5` = 5, `10` = 10, `15` = 15, `2lnn` = 2 * log(n))
plans <- list(RIT = list(index = seq_len(n), target = n0, s = Inf))
for (k in seq_along(s_grid)) {
  set.seed(seed + 100L + k)
  m <- floor(s_grid[k] * n1)
  selected <- controls[rbinom(n0, 1L, m / n0) == 1L]
  plans[[names(s_grid)[k]]] <- list(index = c(selected, cases), target = m, s = unname(s_grid[k]))
}

out <- file.path(dirname(data_file), "results", paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid()))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(seed = seed, workers = workers, block_size = block_size,
             scheduling = "continuous dynamic queue; one row-block cache per worker",
             data_md5 = unname(tools::md5sum(data_file)), n = n, n1 = n1, n0 = n0,
             groups = groups, I = I, J = J, plans = plans, alpha = alpha,
             calibration = "upper-tailed high-dimensional normal approximation",
             preprocessing = "existing values; no rescaling; within-group pairwise products in G4/G5/G6",
             session = sessionInfo()), file.path(out, "run_details.rds"))

# Compare RIT and BIT for the seven merchant feature groups.
run_analysis <- function() {
  cat("Starting", workers, "R workers ...\n"); flush.console()
  cl <- if (workers > 1L) start_workers() else NULL
  if (!is.null(cl)) {
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("kernel_distance", "distance_job", "cached_distance_job"), envir = environment(distance_job))
  }
  worker_pids <- if (is.null(cl)) Sys.getpid() else unlist(parallel::clusterCall(cl, Sys.getpid))
  results <- dimensions <- feature_info <- schedules <- list()
  total <- length(groups) * 2L * length(plans)
  for (g in names(groups)) {
    G <- build_group(d, groups[[g]], g %in% c("G4", "G5", "G6"))
    cat(sprintf("\nPreparing %s | %s | %d features ...\n", g, group_names[g], ncol(G)))
    flush.console()
    n_main <- sum(colnames(G) %in% groups[[g]])
    dimensions[[g]] <- data.frame(group_id = g, group = unname(group_names[g]),
                                  main = n_main, interaction = ncol(G) - n_main, p = ncol(G))
    feature_info[[g]] <- data.frame(group_id = g, group = unname(group_names[g]), feature = colnames(G))
    write.csv(do.call(rbind, dimensions), file.path(out, "group_dimensions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
    write.csv(do.call(rbind, feature_info), file.path(out, "feature_groups.csv"), row.names = FALSE, fileEncoding = "UTF-8")
    cat(sprintf("\n%s | %s | %d features\n", g, group_names[g], ncol(G)))
    for (kernel in c("dcov", "IPcov")) {
      t0 <- proc.time()[["elapsed"]]
      xi02 <- estimate_xi02(G, I, J, kernel)
      variance_seconds <- proc.time()[["elapsed"]] - t0
      for (label in names(plans)) {
        plan <- plans[[label]]; index <- plan$index
        cat(sprintf("\n[%d/%d] %s | %s | %s\n", length(results) + 1L, total, g, kernel,
                    if (label == "RIT") "RIT" else paste0("BIT s=", label)))
        t0 <- proc.time()[["elapsed"]]
        fit <- blocked_statistic(G, Y, plan$target, kernel, cl, index)
        T <- fit$T
        statistic_seconds <- proc.time()[["elapsed"]] - t0
        se <- (1 + 1 / plan$s) * sqrt(2 * xi02) / n1
        Z <- T / se
        p_value <- pnorm(Z, lower.tail = FALSE)
        results[[length(results) + 1L]] <- data.frame(
          group_id = g, group = unname(group_names[g]), p = ncol(G), kernel = kernel,
          method = if (label == "RIT") "RIT" else "BIT", s_label = label, s = plan$s,
          n = n, n1 = n1, n0 = n0, target_controls = plan$target, actual_controls = length(index) - n1,
          T = T, n1_T = n1 * T, xi02 = xi02, Z = Z, p_value = p_value,
          log10_p = pnorm(Z, lower.tail = FALSE, log.p = TRUE) / log(10),
          critical_value = qnorm(1 - alpha) * se, reject = p_value < alpha, reject_01 = p_value < 0.01,
          statistic_seconds = statistic_seconds, variance_seconds = variance_seconds, workers = workers)
        schedules[[length(results)]] <- cbind(
          data.frame(group_id = g, kernel = kernel, s_label = label,
                     pid = worker_pids), fit$activity)
        write.csv(do.call(rbind, schedules), file.path(out, "worker_schedule.csv"), row.names = FALSE)

        write.csv(do.call(rbind, results), file.path(out, "test_results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
        cat(sprintf("T=%.8g | Z=%.5f | p=%.6g | reject=%s | %.2fs\n",
                    T, Z, p_value, p_value < alpha, statistic_seconds))
      }
    }
    if (!is.null(cl)) {
      parallel::clusterEvalQ(cl, {
        worker_A <- worker_YA <- NULL
        invisible(gc()); NULL
      })
    }
    rm(G); invisible(gc())
  }
  result <- do.call(rbind, results); rownames(result) <- NULL
  result
}

results <- run_analysis()
print(results[, c("group_id", "kernel", "s_label", "T", "Z", "p_value", "reject", "statistic_seconds")], row.names = FALSE)
cat("\nResults saved to:", out, "\n")
