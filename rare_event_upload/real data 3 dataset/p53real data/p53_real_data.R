seed <- 20261210L
block_size <- 512L
workers <- 18L
show_progress <- TRUE
data_file <- "K8.data"
folder <- dirname(data_file)

# Compute pairwise distances for the selected kernel.
distance_matrix <- function(A, B, kernel) {
  aa <- rowSums(A * A); bb <- rowSums(B * B)
  ab <- tcrossprod(A, B)
  if (kernel == "dcov") {
    D <- outer(aa, bb, "+") - 2 * ab

    near <- which(D <= 1e-12 * pmax(1, outer(aa, bb, "+")), arr.ind = TRUE)
    for (r in seq_len(nrow(near))) {
      i <- near[r, 1]; j <- near[r, 2]
      D[i, j] <- sum((A[i, ] - B[j, ])^2)
    }
    return(sqrt(pmax(D, 0)))
  }
  D <- (1 + ab) / outer(sqrt(1 + aa), sqrt(1 + bb))
  D[] <- acos(pmin(1, pmax(-1, D)))
  near <- which(D < 1e-7, arr.ind = TRUE)
  for (r in seq_len(nrow(near))) {
    i <- near[r, 1]; j <- near[r, 2]
    if (all(A[i, ] == B[j, ])) D[i, j] <- 0
  }
  D
}

distance_job <- function(job) {
  D <- distance_matrix(job$A, job$B, job$kernel)
  if (job$diagonal) diag(D) <- 0
  sum(D) * job$weight
}

distance_block_size <- function(na, nb, nw) {
  min(block_size, max(32L, ceiling(max(na, nb) / sqrt(2 * nw))))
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
    fraction <- min(1, done / total)
    eta <- if (done > 0) elapsed * max(0, total - done) / done else Inf
    filled <- floor(24 * fraction)
    line <- sprintf("[%s%s] %5.1f%% | elapsed %s | ETA %s",
                    strrep("=", filled), strrep(" ", 24 - filled),
                    floor(1000 * fraction) / 10, time_text(elapsed), time_text(eta))
    cat(sprintf("\r%-78s", line)); flush.console()
    invisible(NULL)
  }
}

distance_sum <- function(A, B, kernel, within = FALSE, cl = NULL, progress = NULL) {
  nw <- if (is.null(cl)) 1L else length(cl)
  bs <- distance_block_size(nrow(A), nrow(B), nw)
  blocks <- function(N) split(seq_len(N), (seq_len(N) - 1L) %/% bs)
  ia <- blocks(nrow(A)); ib <- blocks(nrow(B))
  pairs <- do.call(rbind, lapply(seq_along(ia), function(i)
    cbind(i = i, j = if (within) seq_len(i) else seq_along(ib))))
  sums <- numeric(nrow(pairs))
  batches <- split(seq_len(nrow(pairs)), (seq_len(nrow(pairs)) - 1L) %/% nw)
  for (ids in batches) {
    jobs <- lapply(ids, function(k) {
      i <- pairs[k, 1]; j <- pairs[k, 2]
      list(A = A[ia[[i]], , drop = FALSE], B = B[ib[[j]], , drop = FALSE],
           kernel = kernel, diagonal = within && i == j,
           weight = if (within && i != j) 2 else 1)
    })
    values <- if (is.null(cl)) lapply(jobs, distance_job) else
      parallel::parLapplyLB(cl, jobs, "distance_job", chunk.size = 1L)
    sums[ids] <- unlist(values, use.names = FALSE)
    if (!is.null(progress))
      progress(sum(lengths(ia)[pairs[ids, 1]] * lengths(ib)[pairs[ids, 2]]))
  }
  sum(sums)
}

# Compute the RIT or BIT statistic for one feature group.
test_statistic <- function(A, B, kernel, m = nrow(A), cl = NULL, show_progress = FALSE) {
  M <- nrow(A); q <- nrow(B)
  if (M < 2L) return(0)
  progress <- NULL
  if (show_progress) {
    nw <- if (is.null(cl)) 1L else length(cl)
    within_work <- function(N) {
      bs <- distance_block_size(N, N, nw)
      (as.double(N)^2 + (N %/% bs) * bs^2 + (N %% bs)^2) / 2
    }
    progress <- make_progress(as.double(M) * q + within_work(M) + within_work(q))
    on.exit(cat("\n"), add = TRUE)
    progress(0)
  }
  T <- 4 * distance_sum(A, B, kernel, cl = cl, progress = progress) / (M * q) -
    2 * distance_sum(A, A, kernel, TRUE, cl, progress) / (M * (M - 1)) -
    2 * distance_sum(B, B, kernel, TRUE, cl, progress) / (q * (q - 1))
  T * M * (M - 1) / (m * (m - 1))
}

# Estimate the variance component used to standardize the test.
estimate_xi02 <- function(A, B, kernel) {
  q <- nrow(A)
  D <- distance_matrix(A, A, kernel); diag(D) <- 0
  C <- distance_matrix(A, B, kernel)
  H <- 2 * (outer(rowMeans(C), rowMeans(C), "+") - D -
              2 * mean(C) + sum(D) / (q * (q - 1)))
  mean(H[upper.tri(H)]^2)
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

cat("Reading K8.data ...\n"); flush.console()
raw <- read.table(data_file, header = FALSE, sep = ",",
                  na.strings = "?", comment.char = "", quote = "",
                  colClasses = c(rep("numeric", 5408), "character", "NULL"))
cat("Removing incomplete rows and standardizing features ...\n"); flush.console()
kept_rows <- which(complete.cases(raw))
d <- raw[kept_rows, ]
Y <- as.integer(d[[5409]] == "active")
X <- as.matrix(d[, 1:5408])
sd_X <- apply(X, 2, sd)
X <- scale(X, scale = replace(sd_X, sd_X == 0, 1))
n <- length(Y); n1 <- sum(Y); n0 <- n - n1
cat(sprintf("K8: raw=%d; removed=%d; n=%d; active=%d; inactive=%d; p=%d\n",
            nrow(raw), nrow(raw) - n, n, n1, n0, ncol(X)))
rm(raw, d); invisible(gc())

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed + 1L)
ij <- sample.int(n, 2L * n1, replace = FALSE)
I <- ij[seq_len(n1)]; J <- ij[n1 + seq_len(n1)]
controls <- which(Y == 0L); cases <- which(Y == 1L)
s_values <- c(`5` = 5, `10` = 10, `15` = 15, `2lnn` = 2 * log(n))
draws <- lapply(seq_along(s_values), function(k) {
  set.seed(seed + 100L + k)
  m <- floor(s_values[k] * n1)
  selected <- controls[rbinom(n0, 1L, m / n0) == 1L]
  list(index = selected, m = m, s = unname(s_values[k]))
})
names(draws) <- names(s_values)
plans <- c(list(RIT = list(index = controls, m = n0, s = Inf)), draws)

out <- file.path(folder, "results", paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid()))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
run_details <- list(seed = seed, workers = workers, block_size = block_size,
                    n = n, n1 = n1, n0 = n0, kept_rows = kept_rows,
                    center = attr(X, "scaled:center"), scale = attr(X, "scaled:scale"),
                    I = I, J = J, BIT_controls = draws, session = sessionInfo())

groups <- list(`2D` = 1:4826, `3D` = 4827:5408)

# Compare RIT and BIT for the 2D and 3D p53 features.
run_analysis <- function() {
  cat("Starting", workers, "parallel R workers ...\n"); flush.console()
  t0 <- proc.time()[["elapsed"]]
  cl <- start_workers()
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("distance_matrix", "distance_job"),
                          envir = environment(distance_job))
  cat("Parallel R workers:", length(cl), "\n")
  run_details$parallel_setup_seconds <- proc.time()[["elapsed"]] - t0
  saveRDS(run_details, file.path(out, "run_details.rds"))
  results <- list()
  for (group in names(groups)) {
    G <- X[, groups[[group]], drop = FALSE]
    for (kernel in c("dcov", "IPcov")) {
      cat(group, kernel, "- estimating variance ...\n"); flush.console()
      t0 <- proc.time()[["elapsed"]]
      xi02 <- estimate_xi02(G[I, , drop = FALSE], G[J, , drop = FALSE], kernel)
      variance_seconds <- proc.time()[["elapsed"]] - t0
      for (label in names(plans)) {
        plan <- plans[[label]]
        task <- if (label == "RIT") "RIT" else paste0("BIT s=", label)
        cat(sprintf("\n[%d/%d] %s | %s | %s\n", length(results) + 1L,
                    length(groups) * 2L * length(plans), group, kernel, task))
        A <- G[plan$index, , drop = FALSE]; B <- G[cases, , drop = FALSE]
        t0 <- proc.time()[["elapsed"]]
        T <- test_statistic(A, B, kernel, plan$m, cl, show_progress)
        seconds <- proc.time()[["elapsed"]] - t0
        null_sd <- (1 + 1 / plan$s) * sqrt(2 * xi02)
        Z <- n1 * T / null_sd
        log_p <- pnorm(Z, lower.tail = FALSE, log.p = TRUE)
        results[[length(results) + 1L]] <- data.frame(
          group = group, kernel = kernel, workers = workers,
          method = if (label == "RIT") "RIT" else "BIT",
          s_label = label, s = plan$s, n = n, n1 = n1, n0 = n0,
          target_controls = plan$m, actual_controls = nrow(A),
          T = T, n1_T = n1 * T, xi02 = xi02, null_sd_n1T = null_sd,
          Z = Z, p_value = exp(log_p), log10_p = log_p / log(10),
          statistic_seconds = seconds, variance_seconds = variance_seconds)
        write.csv(do.call(rbind, results), file.path(out, "test_results.csv"), row.names = FALSE)
      }
    }
    rm(G, A, B); invisible(gc())
  }
  do.call(rbind, results)
}
results <- run_analysis()
print(results[, c("group", "kernel", "method", "s_label", "T", "n1_T", "Z", "p_value")])
cat("Results:", out, "\n")
