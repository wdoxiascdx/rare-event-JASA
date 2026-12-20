Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
           BLIS_NUM_THREADS = "1", MKL_DYNAMIC = "FALSE")

size_config <- list(
  n = 2000L, n1 = 20L, rho = 0.2,
  p_values = c(100L, 500L, 1000L, 5000L),
  s_values = c(3, 5, 7), T_sim = 10000L,
  num_cores = 18L, block_size = 512L, seed = 20270101L,
  output_dir = "high_dimensional_null_size_AR02_n2000_n1_20_s3_5_7_10000_results"
)

size_set_seed <- function(p, replication, for_xi, cfg) {
  value <- as.double(cfg$seed) + 100000 * p + replication +
    if (for_xi) 1000000000 else 0
  if (value >= .Machine$integer.max) stop("Seed exceeds R's integer range.")
  set.seed(as.integer(value), kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
}

size_gaussian_sample <- function(n, p, rho) {
  X <- matrix(rnorm(n * p), n, p)
  if (p > 1L && rho != 0) {
    innovation_sd <- sqrt(1 - rho^2)
    for (j in seq.int(2L, p))
      X[, j] <- rho * X[, j - 1L] + innovation_sd * X[, j]
  }
  X
}

# Sum within-group and between-group distances for both kernels.
size_kernel_sums <- function(X, weights, block_size = 512L) {
  n <- nrow(X)
  norms <- rowSums(X * X)
  starts <- seq.int(1L, n, by = block_size)
  metrics <- c("dcov", "IPcov")
  sums <- setNames(lapply(metrics, function(x)
    matrix(0, ncol(weights), ncol(weights))), metrics)
  for (ii in seq_along(starts)) {
    i <- seq.int(starts[ii], min(n, starts[ii] + block_size - 1L))
    Xi <- X[i, , drop = FALSE]
    for (jj in seq.int(ii, length(starts))) {
      j <- seq.int(starts[jj], min(n, starts[jj] + block_size - 1L))
      inner <- tcrossprod(Xi, X[j, , drop = FALSE])
      kernels <- list(
        dcov = sqrt(pmax(outer(norms[i], norms[j], "+") - 2 * inner, 0)),
        IPcov = acos(pmin(pmax((1 + inner) /
          outer(sqrt(1 + norms[i]), sqrt(1 + norms[j])), -1), 1))
      )
      diagonal_block <- ii == jj
      for (metric in metrics) {
        D <- kernels[[metric]]
        if (diagonal_block) diag(D) <- 0
        contribution <- crossprod(weights[i, , drop = FALSE],
                                  D %*% weights[j, , drop = FALSE])
        sums[[metric]] <- sums[[metric]] + contribution
        if (!diagonal_block)
          sums[[metric]] <- sums[[metric]] + t(contribution)
      }
    }
  }
  sums
}

# Estimate xi_{0,2} from two disjoint subsamples of the pooled data.
size_xi_once <- function(X, n1) {
  index <- sample.int(nrow(X), 2L * n1)
  U <- X[index, , drop = FALSE]
  I <- seq_len(n1)
  norms <- rowSums(U * U)
  inner <- tcrossprod(U[I, , drop = FALSE], U)
  kernels <- list(
    dcov = sqrt(pmax(outer(norms[I], norms, "+") - 2 * inner, 0)),
    IPcov = acos(pmin(pmax((1 + inner) /
      outer(sqrt(1 + norms[I]), sqrt(1 + norms)), -1), 1))
  )
  vapply(kernels, function(K) {
    D <- K[, I, drop = FALSE]
    m <- rowMeans(K[, n1 + I, drop = FALSE])
    upper <- upper.tri(D)
    H <- outer(m, m, "+") - D - 2 * mean(m) + mean(D[upper])
    4 * mean(H[upper]^2)
  }, numeric(1))
}

size_variance_n1T <- function(xi02, s) {
  2 * xi02 * (1 + 1 / s)^2
}

# Evaluate RIT and BIT on one sample under the null.
size_simulation_rep <- function(replication, p, cfg) {
  size_set_seed(p, replication, FALSE, cfg)
  n <- cfg$n
  a <- cfg$n1
  n0 <- n - a
  targets <- c(n0, floor(cfg$s_values * a))
  methods <- c("RIT", paste0("BIT_s", cfg$s_values))
  X <- size_gaussian_sample(n, p, cfg$rho)
  uniforms <- runif(n0)
  size_set_seed(p, replication, TRUE, cfg)
  xi <- size_xi_once(X, a)
  s <- c(Inf, cfg$s_values)
  weights <- matrix(0, n, 1L + length(methods))
  weights[seq_len(a), 1L] <- 1
  control_rows <- seq.int(a + 1L, n)
  weights[control_rows, 2L] <- 1
  for (k in seq_along(cfg$s_values))
    weights[control_rows, k + 2L] <- as.numeric(uniforms < targets[k + 1L] / n0)
  counts <- colSums(weights)[-1L]
  sums <- size_kernel_sums(X, weights, cfg$block_size)
  statistics <- matrix(NA_real_, 2L, length(methods),
                       dimnames = list(c("dcov", "IPcov"), methods))
  variances <- statistics
  for (metric in rownames(statistics)) {
    S <- sums[[metric]]
    AA <- S[1L, 1L]
    for (k in seq_along(methods)) {
      m <- counts[k]
      cross <- S[1L, k + 1L]
      BB <- S[k + 1L, k + 1L]
      statistics[metric, k] <-
        (4 * (m - 1) * (a - 1) * cross - 2 * a * (a - 1) * BB -
           2 * m * (m - 1) * AA) /
        (a * (a - 1) * targets[k] * (targets[k] - 1))
      variances[metric, k] <- size_variance_n1T(xi[metric], s[k])
    }
  }
  Z <- a * statistics / sqrt(variances)
  if (any(!is.finite(Z))) stop("Non-finite standardized statistic.")
  Z
}

save_checkpoint <- function(value, path) {
  if (file.exists(path)) stop("Checkpoint already exists: ", path)
  temporary <- tempfile(tmpdir = dirname(path), fileext = ".tmp")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  suspendInterrupts({
    saveRDS(value, temporary, compress = FALSE)
    if (!file.rename(temporary, path)) stop("Could not save: ", path)
  })
}

run_phase <- function(cl, p, cfg) {
  phase <- "simulation"
  count <- cfg$T_sim
  folder <- file.path(cfg$output_dir, paste0("p", p))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  values <- vector("list", count)
  elapsed <- 0
  files <- sort(list.files(folder, paste0("^", phase, "_[0-9]+_[0-9]+\\.rds$"), full.names = TRUE))
  for (file in files) {
    saved <- readRDS(file)
    ids <- saved$ids
    if (!is.integer(ids) || !length(ids) || anyNA(ids) || any(ids < 1L | ids > count) ||
        anyDuplicated(ids) || any(!vapply(values[ids], is.null, logical(1L))) ||
        length(saved$values) != length(ids)) stop("Invalid checkpoint: ", file)
    values[ids] <- saved$values
    elapsed <- elapsed + saved$seconds
  }
  todo <- which(vapply(values, is.null, logical(1L)))
  cat(sprintf("p=%d %s: %d/%d already saved.\n", p, phase, count-length(todo), count))
  if (length(todo)) for (begin in seq.int(1L, length(todo), by = cfg$num_cores)) {
    ids <- todo[seq.int(begin, min(length(todo), begin + cfg$num_cores - 1L))]
    start <- proc.time()[["elapsed"]]
    batch <- parallel::parLapply(cl, ids, size_simulation_rep, p = p, cfg = cfg)
    seconds <- proc.time()[["elapsed"]] - start
    save_checkpoint(list(ids = as.integer(ids), values = batch, seconds = seconds),
                    file.path(folder, sprintf("%s_%06d_%06d.rds", phase, min(ids), max(ids))))
    values[ids] <- batch
    elapsed <- elapsed + seconds
    done <- count - sum(vapply(values, is.null, logical(1L)))
    cat(sprintf("\r  %d/%d saved; cumulative %.1f s; remaining ~%.1f min.   ",
                done, count, elapsed, elapsed/done*(count-done)/60))
    flush.console()
  }
  cat("\n")
  list(values = values, seconds = elapsed)
}

# Estimate empirical size across feature dimensions.
run_simulation <- function(cfg = size_config) {
  stopifnot(cfg$n1 >= 4L, cfg$n - cfg$n1 >= 4L,
            abs(cfg$rho) < 1,
            cfg$T_sim >= 2L, cfg$T_sim < 100000L,
            cfg$num_cores >= 1L, cfg$block_size >= 1L,
            all(cfg$p_values >= 1L), !anyDuplicated(cfg$p_values),
            all(cfg$s_values >= 1), !anyDuplicated(cfg$s_values),
            all(floor(cfg$s_values * cfg$n1) < cfg$n - cfg$n1))
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  cfg$output_dir <- normalizePath(cfg$output_dir, winslash = "/", mustWork = TRUE)
  functions <- c("size_set_seed", "size_gaussian_sample", "size_kernel_sums",
                 "size_xi_once", "size_variance_n1T", "size_simulation_rep")
  settings <- list(parameters = cfg[setdiff(names(cfg), c("num_cores", "output_dir"))],
                   R = R.version.string, BLAS = unname(extSoftVersion()["BLAS"]),
                   code = lapply(functions, function(name)
                     deparse(body(get(name, envir = environment(run_simulation))))))
  path <- file.path(cfg$output_dir, "settings.rds")
  if (file.exists(path)) {
    if (!identical(readRDS(path), settings)) stop("Settings or R environment differ from the saved run.")
  } else save_checkpoint(settings, path)
  cl <- parallel::makePSOCKcluster(cfg$num_cores)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  parallel::clusterExport(cl, functions, envir = environment(run_simulation))
  invisible(parallel::clusterEvalQ(cl, {
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
      RhpcBLASctl::blas_set_num_threads(1L)
      RhpcBLASctl::omp_set_num_threads(1L)
    }
  }))
  summaries <- timings <- list()
  cat(sprintf("H0 only: n=%d, n1=%d, AR(%.1f), %d replications, %d workers.\n",
              cfg$n, cfg$n1, cfg$rho, cfg$T_sim, cfg$num_cores))
  for (p in cfg$p_values) {
    simulation <- run_phase(cl, p, cfg)
    Z <- do.call(rbind, lapply(simulation$values, function(x) as.vector(t(x))))
    p_values <- matrix(pnorm(Z, lower.tail = FALSE), nrow = nrow(Z), ncol = ncol(Z))
    methods <- c("RIT", paste0("BIT_s", cfg$s_values))
    summaries[[as.character(p)]] <- data.frame(
      n = cfg$n, n1 = cfg$n1, p = p,
      statistic = rep(c("dcov", "IPcov"), each = length(methods)),
      method = rep(methods, 2L), n_rep = nrow(Z),
      size_05 = colMeans(p_values <= .05), size_01 = colMeans(p_values <= .01)
    )
    timings[[as.character(p)]] <- data.frame(
      p = p, simulation_sec = simulation$seconds, total_hours = simulation$seconds/3600)
    write.csv(do.call(rbind, summaries), file.path(cfg$output_dir, "size_summary.csv"), row.names = FALSE)
    write.csv(do.call(rbind, timings), file.path(cfg$output_dir, "runtime_summary.csv"), row.names = FALSE)
    print(summaries[[as.character(p)]], row.names = FALSE)
  }
  cat("Results: ", cfg$output_dir, "\n", sep = "")
  list(size = do.call(rbind, summaries), timing = do.call(rbind, timings))
}

results <- run_simulation(size_config)
