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
block_size <- 512
n_calibration <- 2000
T_calibration <- 80
T_ks <- 1000L
T_plot <- 10000L
num_cores <- 18L
hist_binwidth <- 0.30

p_values_plot <- sort(unique(p_values_plot))
s_values_plot <- sort(unique(s_values_plot))
stopifnot(length(run_stages) > 0L, all(run_stages %in% c("ks", "hist")),
          n1_plot >= 2, n_plot > n1_plot, n_calibration >= 4,
          all(s_values_plot * n1_plot > 1),
          all(s_values_plot * n1_plot < n_plot - n1_plot),
          T_ks >= 2, T_plot >= 2, hist_binwidth > 0)
output_dir <- paste0("dcov_p", paste(p_values_plot, collapse = "_"),
                     "_n", n_plot, "_n1_", n1_plot, "_ks_hist")
dir.create(output_dir, showWarnings = FALSE)

#******************* 生成 AR(rho) 正态数据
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

#******************* 分块汇总欧氏距离，用于 xi 校准
calculate_within_sum <- function(X) {
  n <- nrow(X)
  rows <- matrix(0, n, length(p_values_plot))
  square <- numeric(length(p_values_plot))
  starts <- seq(1, n, by = block_size)
  for (a in seq_along(starts)) {
    ia <- seq(starts[a], min(starts[a] + block_size - 1, n))
    for (b in a:length(starts)) {
      ib <- seq(starts[b], min(starts[b] + block_size - 1, n))
      gram <- matrix(0, length(ia), length(ib))
      norm_a <- numeric(length(ia))
      norm_b <- numeric(length(ib))
      previous_p <- 0
      for (j in seq_along(p_values_plot)) {
        columns <- seq(previous_p + 1, p_values_plot[j])
        Xa <- X[ia, columns, drop = FALSE]
        Xb <- X[ib, columns, drop = FALSE]
        gram <- gram + tcrossprod(Xa, Xb)
        norm_a <- norm_a + rowSums(Xa^2)
        norm_b <- norm_b + rowSums(Xb^2)
        D <- sqrt(pmax(outer(norm_a, norm_b, "+") - 2 * gram, 0))
        if (a == b) diag(D) <- 0
        rows[ia, j] <- rows[ia, j] + rowSums(D)
        if (a != b) rows[ib, j] <- rows[ib, j] + colSums(D)
        square[j] <- square[j] + sum(D^2) * (if (a == b) 1 else 2)
        previous_p <- p_values_plot[j]
      }
    }
  }
  list(rows = rows, total = colSums(rows), square = square)
}

calculate_xi <- function(i) {
  M <- calculate_within_sum(generate_multi_X(n_calibration))
  n <- n_calibration
  4 * (M$square - 2 * colSums(M$rows^2) / (n - 2) +
         M$total^2 / ((n - 1) * (n - 2))) / (n * (n - 3))
}

#******************* 每次同时计算全部 (s, p)，复用距离矩阵
calculate_dcov_plot <- function(i) {
  n0 <- n_plot - n1_plot
  u <- runif(n0)
  selected_u <- u[u < max(s_values_plot) * n1_plot / n0]
  X <- generate_multi_X(n1_plot + length(selected_u))
  cases <- seq_len(n1_plot)
  controls <- lapply(s_values_plot, function(s) {
    n1_plot + which(selected_u < s * n1_plot / n0)
  })
  result <- expand.grid(s = s_values_plot, p = p_values_plot)
  result$replication <- i
  result$n0_actual <- NA_integer_
  result$n0_target <- rep(s_values_plot * n1_plot, length(p_values_plot))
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
      n0_target <- s_values_plot[a] * n1_plot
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
      result$Z[k] <- n1_plot * statistic / sqrt(variance_plot[a, j])
    }
    previous_p <- p_values_plot[j]
  }
  result
}

#******************* 共用xi校准；第二项可读取第一项保存的校准结果
calibration_file <- file.path(output_dir, "xi_calibration.rds")
calibration_signature <- list(
  n = n_plot, n1 = n1_plot, p = p_values_plot, s = s_values_plot,
  rho = rho, block_size = block_size, n_calibration = n_calibration,
  T_calibration = T_calibration, num_cores = num_cores,
  seed = 20260110,
  functions = lapply(list(generate_multi_X, calculate_within_sum, calculate_xi),
                     function(f) deparse(body(f), width.cutoff = 500L))
)

cl <- makeCluster(num_cores)
tryCatch({
  clusterExport(cl, c("n_plot", "n1_plot", "p_values_plot", "s_values_plot",
                      "rho", "block_size", "n_calibration", "generate_multi_X",
                      "calculate_within_sum", "calculate_xi"))
  if ("ks" %in% run_stages || !file.exists(calibration_file)) {
    clusterSetRNGStream(cl, 20260110)
    cat("开始 xi 校准\n")
    record_xi_plot <- do.call(rbind, parLapply(cl, seq_len(T_calibration), calculate_xi))
    saveRDS(list(signature = calibration_signature, record_xi = record_xi_plot),
            calibration_file)
  } else {
    calibration <- readRDS(calibration_file)
    if (!identical(calibration$signature, calibration_signature)) {
      stop("保存的xi校准与当前设定不同；请先运行ks任务重新校准。")
    }
    record_xi_plot <- calibration$record_xi
  }
  xi_02_plot <- colMeans(record_xi_plot)
  xi_11_plot <- xi_02_plot / 4
  xi_20_plot <- xi_02_plot

  #******************* 各组 n1 * statistic 的方差：沿用原公式
  variance_plot <- matrix(0, length(s_values_plot), length(p_values_plot))
  n0_plot <- n_plot - n1_plot
  for (a in seq_along(s_values_plot)) {
    n0_target <- s_values_plot[a] * n1_plot
    prob <- n0_target / n0_plot
    B2 <- n0_plot * (n0_plot - 1) * prob^2
    B3 <- B2 * (n0_plot - 2) * prob
    B4 <- B3 * (n0_plot - 3) * prob
    variance_plot[a, ] <- (
      2 * xi_02_plot * n1_plot / (n1_plot - 1) * (B4 + 4 * B3 + 2 * B2) +
        16 * xi_11_plot * n1_plot * (B3 + B2) +
        2 * xi_20_plot * n1_plot^2 * B2
    ) / (n0_target^2 * (n0_target - 1)^2)
  }

  clusterExport(cl, c("variance_plot", "calculate_dcov_plot"))

  #******************* 任务1：1000次模拟及KS检验
  if ("ks" %in% run_stages) {
    clusterSetRNGStream(cl, 20260111)
    cat("任务1：", T_ks, "次模拟，用于KS检验\n")
    # 保留一次完整的parLapply；拆批或更换进程数会改变原来的随机数分配。
    df_dcov_ks <- do.call(rbind, parLapply(cl, seq_len(T_ks), calculate_dcov_plot))
    write.csv(df_dcov_ks, file.path(output_dir, "standardized_statistics.csv"),
              row.names = FALSE)
    # 与原代码相同：从保存的CSV读回后进行KS检验。
    df_dcov_ks <- read.csv(file.path(output_dir, "standardized_statistics.csv"))
    # H0: Z ~ N(0,1)。不按样本均值和标准差重新标准化，不删去尾部观测。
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
    cat("\nKS 检验：H0 为 N(0,1)；n_rep 为模拟重复次数\n")
    print(ks_results, digits = 5, row.names = FALSE)
    write.csv(ks_results, file.path(output_dir, "ks_results.csv"), row.names = FALSE)
  }

  #******************* 任务2：另外10000次模拟，仅用于绘图
  if ("hist" %in% run_stages) {
    clusterSetRNGStream(cl, 20260112)
    cat("任务2：", T_plot, "次模拟，用于直方图\n")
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
  # 保留所有观测，不按模拟样本均值或标准差重新标准化。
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

  # 0 是柱子的边界，不是柱子的中心；不画零频数柱。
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
