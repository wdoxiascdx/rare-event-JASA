Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
library(parallel)
library(ggplot2)

run_stages <- c("ks", "hist")
set.seed(20260110)
n_plot <- 5000
n1_plot <- 200
p_values_plot <- c(20,50,100)
s_values_plot <- c(3, 5, 10)
rho <- 0
T_ks <- 1000L
T_plot <- 10000L
num_cores <- 18L
hist_binwidth <- 0.30

p_values_plot <- sort(unique(p_values_plot))
s_values_plot <- sort(unique(s_values_plot))
targets_plot <- floor(s_values_plot * n1_plot)
stopifnot(length(run_stages) > 0L, all(run_stages %in% c("ks", "hist")),
          n1_plot >= 2, n_plot >= 2 * n1_plot,
          all(targets_plot > 1),
          all(targets_plot < n_plot - n1_plot),
          T_ks >= 2, T_plot >= 2, hist_binwidth > 0)
output_dir <- paste0("dcov_p", paste(p_values_plot, collapse = "_"),
                     "_n", n_plot, "_n1_", n1_plot, "_ks_hist_results")
dir.create(output_dir, showWarnings = FALSE)

generate_multi_X <- function(n) {
  p <- max(p_values_plot)
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  if (p > 1) {
    for (j in 2:p) {
      X[, j] <- rho * X[, j - 1] + sqrt(1 - rho^2) * X[, j]
    }
  }
  X
}

# Estimate xi_{0,2} for each dimension using two disjoint subsamples.
calculate_xi <- function(X, selected) {
  state <- .Random.seed
  on.exit(assign(".Random.seed", state, envir = .GlobalEnv))
  xi_seed <<- parallel::nextRNGSubStream(xi_seed)
  assign(".Random.seed", xi_seed, envir = .GlobalEnv)
  index <- sample.int(n_plot, 2L * n1_plot)
  used <- c(rep(TRUE, n1_plot), selected)
  pool <- matrix(0, n_plot, ncol(X))
  pool[used, ] <- X
  if (any(!used)) pool[!used, ] <- generate_multi_X(sum(!used))
  I <- index[seq_len(n1_plot)]
  J <- index[n1_plot + seq_len(n1_plot)]
  vapply(p_values_plot, function(p) {
    A <- pool[I, seq_len(p), drop = FALSE]
    B <- pool[J, seq_len(p), drop = FALSE]
    D <- as.matrix(dist(A))
    C <- sqrt(pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B), 0))
    m <- rowMeans(C)
    upper <- upper.tri(D)
    H <- outer(m, m, "+") - D - 2 * mean(m) + mean(D[upper])
    4 * mean(H[upper]^2)
  }, numeric(1))
}

# Compute standardized BIT statistics for KS tests and histograms.
calculate_dcov_plot <- function(i) {
  n0 <- n_plot - n1_plot
  u <- runif(n0)
  selected <- u < max(targets_plot) / n0
  selected_u <- u[selected]
  X <- generate_multi_X(n1_plot + length(selected_u))
  xi02 <- calculate_xi(X, selected)
  cases <- seq_len(n1_plot)
  controls <- lapply(targets_plot, function(target) {
    n1_plot + which(selected_u < target / n0)
  })
  result <- expand.grid(s = s_values_plot, p = p_values_plot)
  result$replication <- i
  result$n0_actual <- NA_integer_
  result$n0_target <- rep(targets_plot, length(p_values_plot))
  result$statistic <- NA_real_
  result$Z <- NA_real_
  gram <- matrix(0, nrow(X), nrow(X))
  norm_X <- numeric(nrow(X))
  previous_p <- 0
  for (j in seq_along(p_values_plot)) {
    columns <- seq(previous_p + 1, p_values_plot[j])
    X_new <- X[, columns, drop = FALSE]
    gram <- gram + tcrossprod(X_new)
    norm_X <- norm_X + rowSums(X_new^2)
    D <- sqrt(pmax(outer(norm_X, norm_X, "+") - 2 * gram, 0))
    diag(D) <- 0
    sum_11 <- sum(D[cases, cases, drop = FALSE])
    for (a in seq_along(s_values_plot)) {
      index0 <- controls[[a]]
      m <- length(index0)
      n0_target <- targets_plot[a]
      statistic <- 0
      if (m >= 2) {
        sum_01 <- sum(D[index0, cases, drop = FALSE])
        sum_00 <- sum(D[index0, index0, drop = FALSE])
        statistic <- (
          4 * (m - 1) * (n1_plot - 1) * sum_01 -
            2 * n1_plot * (n1_plot - 1) * sum_00 -
            2 * m * (m - 1) * sum_11
        ) / (n1_plot * (n1_plot - 1) * n0_target * (n0_target - 1))
      }
      k <- (j - 1) * length(s_values_plot) + a
      result$n0_actual[k] <- m
      result$statistic[k] <- statistic
      variance <- 2 * xi02[j] * (1 + 1 / s_values_plot[a])^2
      result$Z[k] <- n1_plot * statistic / sqrt(variance)
    }
    previous_p <- p_values_plot[j]
  }
  result
}

cl <- makeCluster(num_cores)
tryCatch({
  clusterExport(cl, c("n_plot", "n1_plot", "p_values_plot", "s_values_plot",
                      "targets_plot", "rho", "generate_multi_X", "calculate_xi", "calculate_dcov_plot"))

  if ("ks" %in% run_stages) {
    clusterSetRNGStream(cl, 20260111)
    invisible(clusterEvalQ(cl, { xi_seed <- .Random.seed; NULL }))
    cat("Task 1 uses", T_ks, "replications for the KS test.\n")

    df_dcov_ks <- do.call(rbind, parLapply(cl, seq_len(T_ks), calculate_dcov_plot))
    write.csv(df_dcov_ks, file.path(output_dir, "standardized_statistics.csv"),
              row.names = FALSE)

    df_dcov_ks <- read.csv(file.path(output_dir, "standardized_statistics.csv"))

    ks_results <- expand.grid(s = s_values_plot, p = p_values_plot)
    ks_results$n_rep <- NA_integer_
    ks_results$KS_D <- NA_real_
    ks_results$KS_p_value <- NA_real_
    for (i in seq_len(nrow(ks_results))) {
      Z <- df_dcov_ks$Z[df_dcov_ks$s == ks_results$s[i] &
                           df_dcov_ks$p == ks_results$p[i]]
      test <- ks.test(Z, "pnorm", mean = 0, sd = 1,
                      alternative = "two.sided", exact = FALSE)
      ks_results$n_rep[i] <- length(Z)
      ks_results$KS_D[i] <- unname(test$statistic)
      ks_results$KS_p_value[i] <- test$p.value
    }
    cat("\nUnder H0, the KS test compares the simulated statistics with N(0,1). n_rep is the number of replications.\n")
    print(ks_results, digits = 5, row.names = FALSE)
    write.csv(ks_results, file.path(output_dir, "ks_results.csv"), row.names = FALSE)
  }

  if ("hist" %in% run_stages) {
    clusterSetRNGStream(cl, 20260112)
    invisible(clusterEvalQ(cl, { xi_seed <- .Random.seed; NULL }))
    cat("Task 2 uses", T_plot, "replications for the histograms.\n")
    df_dcov_plot <- do.call(rbind, parLapply(cl, seq_len(T_plot), calculate_dcov_plot))
    write.csv(df_dcov_plot,
              file.path(output_dir, paste0("standardized_statistics_hist_", T_plot, ".csv")),
              row.names = FALSE)
  }
}, finally = stopCluster(cl))

if ("hist" %in% run_stages) {
  library(ggplot2)
  df_dcov_plot <- read.csv(
    file.path(output_dir, paste0("standardized_statistics_hist_", T_plot, ".csv")))
  p_values_plot <- sort(unique(df_dcov_plot$p))
  s_values_plot <- sort(unique(df_dcov_plot$s))

  df_dcov_plot$p_label <- factor(df_dcov_plot$p, levels = p_values_plot,
                                 labels = paste("p =", p_values_plot))
  df_dcov_plot$s_label <- factor(df_dcov_plot$s, levels = s_values_plot,
                                 labels = paste("s =", s_values_plot))
  plot_theme <- theme_bw(base_size = 14) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          panel.border = element_rect(color = "grey80", linewidth = 0.4),
          panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
          panel.grid.minor = element_blank(), axis.ticks = element_blank(),
          panel.spacing = grid::unit(0.08, "in"))

  plot_hist <- ggplot(df_dcov_plot, aes(x = Z)) +
    geom_histogram(
      aes(y = after_stat(ifelse(count > 0, density, NA_real_))),
      binwidth = hist_binwidth, boundary = 0, position = "identity",
      fill = "#69B3A2", alpha = 0.6, color = "white",
      linewidth = 0.3, na.rm = TRUE
    ) +
    stat_function(fun = dnorm, xlim = c(-4.4, 4.4), n = 1001,
                  color = "red", linetype = "dashed", linewidth = 0.8) +
    facet_grid(s_label ~ p_label) +
    scale_x_continuous(breaks = seq(-4, 4, by = 2)) +
    scale_y_continuous(breaks = c(0, 0.2, 0.4)) +
    coord_cartesian(xlim = c(-4.4, 4.4), ylim = c(-0.02, 0.55), expand = FALSE) +
    labs(x = NULL, y = NULL) + plot_theme

  print(plot_hist)
  ggsave(file.path(output_dir, "histogram.png"), plot_hist,
         width = 12, height = 7, units = "in", dpi = 300, bg = "white")
  ggsave(file.path(output_dir, "histogram.pdf"), plot_hist,
         width = 12, height = 7, units = "in", bg = "white")
}
