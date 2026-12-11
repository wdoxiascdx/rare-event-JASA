cmp_config <- list(
  n_values = c(1000L, 2000L),
  n1_values = c(20L, 30L, 50L),
  p = 50L, rho = 0.2,
  signal_dimensions = 10L, mean_shift = 0.25, logistic_coef = 0.2,
  s_multiplier = 2,
  T_sim = 5000L,                 # 每个方法/设定/备择例子的 power 重复次数
  B_perm = 1000L,                # 竞争方法每次完整检验的置换次数
  ess_k = 11L,
  n_calibration = 1000L, T_calibration = 80L,
  block_size = 512L,
  num_cores = 18L,               # 18 个 R 进程；每个检验/置换内部单线程
  checkpoint_every = 20L,
  seed = 20261125L,
  rng_kind = c("Mersenne-Twister", "Inversion", "Rejection"),
  output_dir = "bit_vs_full_n5000_2000_n1_20_30_50_power1000"
)

#******************* ESS-NN 与 MMD 的计算核心
cmp_cpp_source <- '
#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
#include <utility>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

double ess_value(const NumericMatrix& x, const IntegerVector& y, int k,
                 bool distance_input, List* audit = NULL) {
  const int n = y.size();
  int n1 = std::accumulate(y.begin(), y.end(), 0);
  int small_label = n1 <= n-n1 ? 1 : 0;
  std::vector<int> small, big, inverse(n, -1);
  for (int i=0; i<n; ++i) {
    if (y[i] == small_label) small.push_back(i);
    else { inverse[i] = big.size(); big.push_back(i); }
  }
  int a=small.size(), b=big.size();
  if (a < 2 || k < 1 || k >= 2*a-1) stop("Invalid ESS-NN group size or k");
  std::vector<int> pool(b), position(b);
  std::iota(pool.begin(), pool.end(), 0);
  std::iota(position.begin(), position.end(), 0);
  auto swap_pool = [&](int u, int v) {
    std::swap(pool[u], pool[v]); position[pool[u]]=u; position[pool[v]]=v;
  };
  auto distance = [&](int i, int j) {
    if (distance_input) return x(i,j);
    double ans=0;
    for (int h=0; h<x.ncol(); ++h) { double d=x(i,h)-x(j,h); ans+=d*d; }
    return ans;
  };
  double sum_small=0, sum_big=0;
  List candidates(audit ? n : 0), neighbors(audit ? n : 0);
  NumericVector point_scores(audit ? n : 0);
  std::vector<std::pair<double,int> > d; d.reserve(2*a-1);
  for (int i=0; i<n; ++i) {
    d.clear();
    for (int j : small) if (j != i) d.emplace_back(distance(i,j),j);
    bool in_small = y[i] == small_label;
    int available = b, take=a;
    if (!in_small) {
      swap_pool(position[inverse[i]],b-1); // anchor stays in the subsample
      available=b-1; take=a-1;           // but never in its own neighbor set
    }
    for (int h=0; h<take; ++h) {
      int r=h+(int)std::floor(R::runif(0.0,1.0)*(available-h));
      swap_pool(h,r);
      int j=big[pool[h]]; d.emplace_back(distance(i,j),j);
    }
    if (audit) {
      IntegerVector ids(d.size());
      for (unsigned h=0; h<d.size(); ++h) ids[h]=d[h].second+1;
      candidates[i]=ids;
    }
    // Index breaks exact distance ties without using group labels.
    std::nth_element(d.begin(),d.begin()+k,d.end());
    int matches=0;
    for (int h=0; h<k; ++h) matches += (y[d[h].second] == y[i]);
    double score=(double)matches/k;
    if (in_small) sum_small+=score; else sum_big+=score;
    if (audit) {
      IntegerVector ids(k);
      for (int h=0; h<k; ++h) ids[h]=d[h].second+1;
      neighbors[i]=ids; point_scores[i]=score;
    }
  }
  if (audit) *audit=List::create(_["candidates"]=candidates,
    _["neighbors"]=neighbors, _["point_scores"]=point_scores);
  return 0.5*(sum_small/a+sum_big/b);
}

// [[Rcpp::export]]
List cpp_ess_stat(NumericMatrix x, IntegerVector y, int k,
                  bool distance_input=false, bool trace=false) {
  List audit;
  double stat=ess_value(x,y,k,distance_input,trace ? &audit : NULL);
  return List::create(_["statistic"]=stat, _["audit"]=audit);
}

void random_labels(IntegerVector& z, std::vector<int>& pool, int n1) {
  std::fill(z.begin(),z.end(),0);
  int n=z.size();
  for (int j=0; j<n1; ++j) {
    int r=j+(int)std::floor(R::runif(0.0,1.0)*(n-j));
    std::swap(pool[j],pool[r]); z[pool[j]]=1;
  }
}

// [[Rcpp::export]]
List cpp_ess_test(NumericMatrix d2, IntegerVector y, int k, int B) {
  int n=y.size(), n1=std::accumulate(y.begin(),y.end(),0), exceed=0;
  double obs=ess_value(d2,y,k,true);
  std::vector<int> pool(n); std::iota(pool.begin(),pool.end(),0);
  IntegerVector z(n);
  for (int r=0; r<B; ++r) {
    if (r % 10 == 0) checkUserInterrupt();
    random_labels(z,pool,n1);
    double value=ess_value(d2,z,k,true);
    // ESS has rational, often tied scores; absorb floating point round-off.
    exceed += (value >= obs-1e-12);
  }
  return List::create(_["statistic"]=obs, _["p_value"]=(1.0+exceed)/(B+1.0),
    _["n_permutations"]=B, _["permutation_exceedances"]=exceed);
}

double mmd_value(const NumericMatrix& K, const IntegerVector& y,
                 const std::vector<double>& rows, double total) {
  int n=y.size(), n1=std::accumulate(y.begin(),y.end(),0);
  int label=n1<=n-n1 ? 1 : 0;
  std::vector<int> A;
  for (int i=0; i<n; ++i) if (y[i]==label) A.push_back(i);
  int a=A.size(), b=n-a;
  if (a<2) stop("MMD requires at least two observations in each group");
  double aa=0, row_a=0;
  for (int i : A) {
    row_a+=rows[i];
    for (int j : A) aa+=K(i,j); // diagonal of K is zero
  }
  double ab=row_a-aa, bb=total-aa-2*ab;
  return aa/((double)a*(a-1)) + bb/((double)b*(b-1)) - 2*ab/((double)a*b);
}

// [[Rcpp::export]]
List cpp_mmd_test(NumericMatrix K, IntegerVector y, int B=0) {
  int n=y.size(), n1=std::accumulate(y.begin(),y.end(),0), exceed=0;
  std::vector<double> rows(n,0.0); double total=0;
  for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) rows[i]+=K(i,j);
  for (double v : rows) total+=v;
  double obs=mmd_value(K,y,rows,total);
  std::vector<int> pool(n); std::iota(pool.begin(),pool.end(),0);
  IntegerVector z(n);
  for (int r=0; r<B; ++r) {
    if (r % 50 == 0) checkUserInterrupt();
    random_labels(z,pool,n1);
    exceed += (mmd_value(K,z,rows,total) >= obs-1e-12);
  }
  return List::create(_["statistic"]=obs,
    _["p_value"]=(B>0 ? (1.0+exceed)/(B+1.0) : NA_REAL),
    _["n_permutations"]=B, _["permutation_exceedances"]=(B>0 ? exceed : NA_INTEGER));
}
'

#******************* 数据与 BIT
cmp_seed <- function(g, replication, scenario, slot, stage, cfg) {
  # 每个任务独立定种子；不依赖核心数、分批方式和完成顺序。
  # 模拟使用 stage=0；xi 使用独立的种子区间。
  as.integer(cfg$seed + stage*300000000 + g*10000000 +
               replication*1000 + scenario*100 + slot)
}

cmp_X <- function(n, cfg) {
  X <- matrix(rnorm(n*cfg$p), n, cfg$p)
  if (cfg$p > 1L) for (j in 2:cfg$p)
    X[,j] <- cfg$rho*X[,j-1L] + sqrt(1-cfg$rho^2)*X[,j]
  X
}

cmp_data <- function(n, n1, scenario, cfg) {
  X <- cmp_X(n,cfg)
  y <- c(rep.int(1L,n1),rep.int(0L,n-n1))
  active <- seq_len(cfg$signal_dimensions)
  if (scenario == 2L) X[y==1L,active] <- X[y==1L,active] + cfg$mean_shift
  if (scenario == 3L) {
    pr <- plogis(log(n1/(n-n1)) + cfg$logistic_coef*rowSums(X[,active,drop=FALSE]))
    y <- rbinom(n,1,pr)
    difference <- sum(y)-n1
    if (difference>0) {
      ids <- which(y==1L); y[ids[sample.int(length(ids),difference)]] <- 0L
    } else if (difference<0) {
      ids <- which(y==0L); y[ids[sample.int(length(ids),-difference)]] <- 1L
    }
    # 与旧脚本一致：logistic 生成后随机改标签以固定 n1。
    # 这不是严格的 conditional-logistic 抽样，不作此解释。
  }
  list(X=X,y=as.integer(y))
}

cmp_distance <- function(X, W, metric) {
  xx <- rowSums(X^2); ww <- rowSums(W^2); ip <- tcrossprod(X,W)
  if (metric=="dcor") return(sqrt(pmax(outer(xx,ww,"+")-2*ip,0)))
  acos(pmin(pmax((1+ip)/outer(sqrt(1+xx),sqrt(1+ww)), -1),1))
}

cmp_within <- function(X, metric, block_size, details=FALSE) {
  n <- nrow(X); total <- square <- 0; rows <- numeric(n)
  starts <- seq.int(1L,n,by=block_size)
  for (ii in seq_along(starts)) {
    i <- starts[ii]:min(n,starts[ii]+block_size-1L)
    for (jj in ii:length(starts)) {
      j <- starts[jj]:min(n,starts[jj]+block_size-1L)
      D <- cmp_distance(X[i,,drop=FALSE],X[j,,drop=FALSE],metric)
      same <- ii==jj
      if (same) diag(D) <- 0
      total <- total + if (same) sum(D) else 2*sum(D)
      if (details) {
        square <- square + if (same) sum(D^2) else 2*sum(D^2)
        rows[i] <- rows[i]+rowSums(D)
        if (!same) rows[j] <- rows[j]+colSums(D)
      }
    }
  }
  list(total=total,square=square,rows=rows)
}

cmp_cross <- function(X, W, metric, block_size) {
  total <- 0
  for (i0 in seq.int(1L,nrow(X),by=block_size)) {
    i <- i0:min(nrow(X),i0+block_size-1L)
    for (j0 in seq.int(1L,nrow(W),by=block_size)) {
      j <- j0:min(nrow(W),j0+block_size-1L)
      total <- total+sum(cmp_distance(X[i,,drop=FALSE],W[j,,drop=FALSE],metric))
    }
  }
  total
}

cmp_xi_once <- function(i,cfg) {
  do.call(RNGkind,as.list(cfg$rng_kind))
  set.seed(cfg$seed+1000000000L+i)
  X <- cmp_X(cfg$n_calibration,cfg); n <- nrow(X)
  vapply(c("dcor","ipcor"),function(metric) {
    M <- cmp_within(X,metric,cfg$block_size,TRUE)
    4*(M$square-2*sum(M$rows^2)/(n-2)+M$total^2/((n-1)*(n-2)))/(n*(n-3))
  },numeric(1))
}

cmp_variance <- function(n,n1,target,xi02) {
  # H0 下 xi02=4*E[k(X,X')^2]，k 为总体双中心化距离核。
  # 条件于实际 controls 数 m，BIT 是该子样本完整统计量乘以 m*(m-1)/[target*(target-1)]。
  # 对 m~Binomial(n0,target/n0) 取期望，得到下面的有限样本零假设方差。
  n0 <- n-n1; prob <- target/n0
  B2 <- n0*(n0-1)*prob^2
  B3 <- B2*(n0-2)*prob; B4 <- B3*(n0-3)*prob
  (2*xi02*n1/(n1-1)*(B4+4*B3+2*B2) +
     16*(xi02/4)*n1*(B3+B2) + 2*xi02*n1^2*B2)/(target^2*(target-1)^2)
}

cmp_bit_stat <- function(X,y,target,metric,cfg) {
  A <- X[y==1L,,drop=FALSE]; B <- X[y==0L,,drop=FALSE]
  a <- nrow(A); m <- nrow(B)
  C <- cmp_cross(A,B,metric,cfg$block_size)
  AA <- cmp_within(A,metric,cfg$block_size)$total
  BB <- cmp_within(B,metric,cfg$block_size)$total
  (4*(m-1)*(a-1)*C - 2*a*(a-1)*BB - 2*m*(m-1)*AA)/
    (a*(a-1)*target*(target-1))
}

# Ball 1.3.13 的 bd.test 会调用 set.seed(NULL)；恢复外部 RNG 状态，防止污染模拟。
cmp_ball <- function(X,y,B,seed) {
  saved_seed <- .Random.seed
  on.exit(assign(".Random.seed",saved_seed,envir=.GlobalEnv))
  Ball::bd.test(x=X[y==1L,,drop=FALSE],y=X[y==0L,,drop=FALSE],
                num.permutations=B,method="permutation",weight="constant",
                num.threads=1L,seed=seed)
}

cmp_test <- function(X,y,method,n,n1,target,xi,cfg,seed,stat_only=FALSE) {
  do.call(RNGkind,as.list(cfg$rng_kind))
  set.seed(seed)
  answer <- list(statistic=NA_real_,Z=NA_real_,p_value=1,
    variance_n1T=NA_real_,xi02_used=NA_real_,critical_stat_05=NA_real_,
    n_permutations=0L,permutation_exceedances=NA_integer_,
    ess_k=NA_integer_,bandwidth=NA_real_,status="ok")
  a <- min(sum(y),length(y)-sum(y))
  if (a<1L || (a<2L && method!="BD")) {
    answer$status <- "insufficient_group"
    if (method=="ESS-NN" && a==1L) { answer$statistic <- 0; answer$ess_k <- 1L }
    return(answer)
  }
  B <- if (stat_only) 0L else cfg$B_perm
  if (grepl("^BIT-",method)) {
    metric <- if (grepl("IPcov",method,fixed=TRUE)) "ipcor" else "dcor"
    answer$statistic <- cmp_bit_stat(X,y,target,metric,cfg)
    answer$xi02_used <- xi[[metric]]
    answer$variance_n1T <- cmp_variance(n,n1,target,answer$xi02_used)
    answer$Z <- n1*answer$statistic/sqrt(answer$variance_n1T)
    answer$critical_stat_05 <- qnorm(.95)*sqrt(answer$variance_n1T)/n1
    answer$p_value <- pnorm(answer$Z,lower.tail=FALSE)
  } else if (method=="ESS-NN") {
    answer$ess_k <- min(cfg$ess_k,2L*a-2L)
    if (stat_only) {
      answer$statistic <- cpp_ess_stat(X,y,answer$ess_k)$statistic
      answer$p_value <- NA_real_
    } else {
      xx <- rowSums(X^2)
      D2 <- pmax(outer(xx,xx,"+")-2*tcrossprod(X),0); diag(D2) <- 0
      v <- cpp_ess_test(D2,y,answer$ess_k,B)
      answer$statistic <- v$statistic; answer$p_value <- v$p_value
      answer$n_permutations <- v$n_permutations
      answer$permutation_exceedances <- v$permutation_exceedances
    }
  } else if (method=="BD") {
    v <- cmp_ball(X,y,B,seed)
    answer$statistic <- if (stat_only) unname(v) else unname(v$statistic)
    answer$p_value <- if (stat_only) NA_real_ else unname(v$p.value)
    if (!stat_only) {
      answer$n_permutations <- as.integer(v$replicates)
      # 官方包不返回置换统计量向量；由其 (1+count)/(B+1) 精确还原计数。
      count <- answer$p_value*(answer$n_permutations+1)-1
      if (length(count)!=1L || !is.finite(count) || abs(count-round(count))>1e-7)
        stop("Ball 返回的 p 值与 Monte Carlo 置换计数不一致。")
      answer$permutation_exceedances <- as.integer(round(count))
    }
  } else if (method=="MMD") {
    xx <- rowSums(X^2)
    D2 <- pmax(outer(xx,xx,"+")-2*tcrossprod(X),0); diag(D2) <- 0
    # Median Euclidean distance, then square: specifies the bandwidth convention exactly.
    answer$bandwidth <- median(sqrt(D2[lower.tri(D2)]))
    if (answer$bandwidth<=0) stop("MMD pooled median distance is zero.")
    K <- exp(-D2/(2*answer$bandwidth^2)); diag(K) <- 0
    rm(D2)
    v <- cpp_mmd_test(K,y,B)
    answer$statistic <- v$statistic; answer$p_value <- v$p_value
    answer$n_permutations <- v$n_permutations
    answer$permutation_exceedances <- v$permutation_exceedances
  } else stop("Unknown method: ",method)
  if (!is.finite(answer$statistic) || (!stat_only &&
      (!is.finite(answer$p_value) || answer$p_value<0 || answer$p_value>1)))
    stop("非有限统计量或无效 p 值：",method,"；不将计算错误当作不拒绝。")
  answer
}

#******************* 五种方法与单次完整检验


cmp_jobs <- function() {
  methods <- data.frame(
    method=c("BIT-dcov","BIT-IPcov","ESS-NN","BD","MMD"),
    input=c("bit","bit","full","full","full"),
    slot=c(15L,16L,12L,13L,14L),stringsAsFactors=FALSE)
  # 保留原方法的随机数编号；删除其他任务不会改变保留方法的计算结果。
  do.call(rbind,lapply(seq_len(nrow(methods)),function(k) {
    data.frame(method_id=k,scenario_id=2:3,
      scenario=c("example1","example2"),
      input=methods$input[k],method=methods$method[k],slot=methods$slot[k],
      stringsAsFactors=FALSE)
  }))
}

cmp_one_test <- function(replication,g,job,cfg,xi) {
  do.call(RNGkind,as.list(cfg$rng_kind))
  n <- g$n; n1 <- g$n1; target <- cfg$s_multiplier*log(n)*n1
  scenario <- job$scenario_id; input <- job$input; method <- job$method
  data_seed <- cmp_seed(g$id,replication,scenario,0L,0L,cfg)
  bit_selection_seed <- NA_integer_
  set.seed(data_seed)
  dat <- cmp_data(n,n1,scenario,cfg)
  selection_sec <- 0
  if (input=="full") {
    ids <- seq_len(n)
  } else if (input=="bit") {
    bit_selection_seed <- cmp_seed(g$id,replication,scenario,1L,0L,cfg)
    set.seed(bit_selection_seed)
    start <- proc.time()[["elapsed"]]
    cases <- which(dat$y==1L); controls <- which(dat$y==0L)
    ids <- c(cases,controls[runif(length(controls))<target/(n-n1)])
    selection_sec <- proc.time()[["elapsed"]]-start
  } else stop("Unknown input: ",input)
  test_seed <- cmp_seed(g$id,replication,scenario,job$slot,0L,cfg)
  gc(FALSE)
  start <- proc.time()[["elapsed"]]
  X <- dat$X[ids,,drop=FALSE]; y <- dat$y[ids]
  method_target <- if (input=="full") n-n1 else target
  v <- cmp_test(X,y,method,n,n1,method_target,xi,cfg,test_seed)
  test_sec <- proc.time()[["elapsed"]]-start+selection_sec
  native <- grepl("^BIT-",method)
  data.frame(n=n,n1=n1,p=cfg$p,rho=cfg$rho,replication=replication,setting_id=g$id,
    scenario=job$scenario,input=input,method=method,
    calibration=if (native) "normal" else "permutation",
    requested_permutations=if (native) 0L else cfg$B_perm,
    n_permutations=v$n_permutations,permutation_exceedances=v$permutation_exceedances,
    permutation_tolerance=if (method %in% c("ESS-NN","MMD")) 1e-12 else 0,
    n_used=length(ids),n_case=sum(y),n_control=sum(y==0L),
    s=if (native) cfg$s_multiplier*log(n) else NA_real_,
    bit_controls_target=if (native) target else NA_real_,
    controls_normalizer=if (native) method_target else NA_real_,
    normalization_expectation_factor=if (native)
      (n-n1)*(n-n1-1)*(method_target/(n-n1))^2/(method_target*(method_target-1)) else NA_real_,
    statistic=v$statistic,Z=v$Z,p_value=v$p_value,status=v$status,
    variance_n1T=v$variance_n1T,xi02_used=v$xi02_used,
    critical_stat_05=v$critical_stat_05,
    reject_05=v$status=="ok" && v$p_value<=.05,
    ess_k=v$ess_k,bandwidth=v$bandwidth,
    data_seed=data_seed,test_seed=test_seed,bit_selection_seed=bit_selection_seed,
    input_id=paste(g$id,replication,scenario,input,sep="_"),
    selection_sec=selection_sec,test_sec=test_sec,
    worker_pid=Sys.getpid(),stringsAsFactors=FALSE)
}

#******************* 只汇报五种方法的 power 与运行时间


cmp_summary <- function(raw,wall_sec,cfg) {
  first <- raw[1L,]
  power05 <- mean(raw$reject_05)
  data.frame(n=first$n,n1=first$n1,p=cfg$p,rho=cfg$rho,
    scenario=first$scenario,input=first$input,method=first$method,
    calibration=first$calibration,requested_permutations=first$requested_permutations,
    min_permutations=min(raw$n_permutations),max_permutations=max(raw$n_permutations),
    s=first$s,n_rep=nrow(raw),
    n_reject_05=sum(raw$reject_05),
    power_05=power05,
    power_MCSE_05=sqrt(power05*(1-power05)/nrow(raw)),
    single_test_sec=first$test_sec,
    power_simulation_wall_sec=wall_sec,num_cores=cfg$num_cores,
    mean_n_used=mean(raw$n_used),mean_n_case=mean(raw$n_case),
    mean_n_control=mean(raw$n_control),
    min_n_case=min(raw$n_case),max_n_case=max(raw$n_case),
    min_ess_k=if (all(is.na(raw$ess_k))) NA_integer_ else min(raw$ess_k,na.rm=TRUE),
    max_ess_k=if (all(is.na(raw$ess_k))) NA_integer_ else max(raw$ess_k,na.rm=TRUE),
    insufficient_group_rate=mean(raw$status!="ok"),stringsAsFactors=FALSE)
}

# 两个备择的功效分别保留；时间可相加，功效不混成一个平均数。
cmp_power_time_table <- function(x, group_columns) {
  keys <- do.call(interaction,c(x[group_columns],list(drop=TRUE,lex.order=TRUE)))
  groups <- split(seq_len(nrow(x)),keys)
  rows <- lapply(groups,function(index) {
    z <- x[index,,drop=FALSE]
    ans <- z[1L,group_columns,drop=FALSE]
    completed <- 0L
    for (example in c("example1","example2")) {
      hit <- which(z$scenario==example)
      if (length(hit)>1L) stop("时间汇总中出现重复的方法/例子批次。")
      available <- length(hit)==1L
      completed <- completed+as.integer(available)
      ans[[paste0("n_rep_",example)]] <- if (available) z$n_rep[hit] else NA_integer_
      ans[[paste0("power_",example)]] <- if (available) z$power_05[hit] else NA_real_
      ans[[paste0("time_",example,"_sec")]] <-
        if (available) z$power_simulation_wall_sec[hit] else NA_real_
      ans[[paste0("single_test_",example,"_sec")]] <-
        if (available) z$single_test_sec[hit] else NA_real_
    }
    ans$completed_examples <- completed
    ans$total_repetitions <- if (completed==2L) sum(z$n_rep) else NA_integer_
    ans$total_time_sec <- if (completed==2L) sum(z$power_simulation_wall_sec) else NA_real_
    ans$total_time_min <- ans$total_time_sec/60
    ans
  })
  out <- do.call(rbind,rows)
  rownames(out) <- NULL
  out
}

cmp_write_tables <- function(summaries,cfg) {
  all_batches <- do.call(rbind,summaries)
  method_order <- c("BIT-dcov","BIT-IPcov","ESS-NN","BD","MMD")
  all_batches <- all_batches[order(all_batches$n1,all_batches$n,
    match(all_batches$method,method_order),all_batches$scenario),,drop=FALSE]
  rownames(all_batches) <- NULL
  write.csv(all_batches,file.path(cfg$output_dir,"power_by_example.csv"),row.names=FALSE)
  display <- cmp_power_time_table(all_batches,c("n","n1","p","rho","input","method"))
  display <- display[order(display$n1,display$n,match(display$method,method_order)),,drop=FALSE]
  rownames(display) <- NULL
  write.csv(display,file.path(cfg$output_dir,"power_time_summary.csv"),row.names=FALSE)
  display
}


# 已完成设定的独立快照；后续设定运行时仍可查看数据框和 CSV。
cmp_publish_snapshot <- function(results,cfg,name,n_values=NULL,show=FALSE) {
  z <- results
  if (!is.null(n_values)) z <- z[z$n %in% n_values,,drop=FALSE]
  if (!nrow(z)) return(invisible(NULL))
  stopifnot(all(z$completed_examples==2L),
    all(z$n_rep_example1==cfg$T_sim),all(z$n_rep_example2==cfg$T_sim))
  rownames(z) <- NULL
  assign(name,z,envir=.GlobalEnv)
  write.csv(z,file.path(cfg$output_dir,paste0(name,".csv")),row.names=FALSE)
  if (show) {
    cat("\n当前已完成设定中，五种方法的结果：\n")
    print(z[,c("n","n1","method","power_example1","power_example2",
               "time_example1_sec","time_example2_sec","total_time_sec")],
          digits=5,row.names=FALSE)
    cat("\n结果数据框：",name,"\nCSV：",file.path(cfg$output_dir,paste0(name,".csv")),"\n",sep="")
    flush.console()
    if (interactive()) try(utils::View(z,title=name),silent=TRUE)
  }
  invisible(z)
}


#******************* 主程序：每个方法单独测量完整的 1000 轮实际耗时
cmp_run <- function(cfg=cmp_config) {
  run_start <- proc.time()[["elapsed"]]
  Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,
             VECLIB_MAXIMUM_THREADS=1,BLIS_NUM_THREADS=1)
  for (package in c("Ball","Rcpp")) if (!requireNamespace(package,quietly=TRUE))
    stop("请先运行 install.packages(c(\"Ball\", \"Rcpp\"))。")
  if (requireNamespace("RhpcBLASctl",quietly=TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
  cfg <- modifyList(cmp_config,cfg)
  do.call(RNGkind,as.list(cfg$rng_kind))
  stopifnot(cfg$p>=cfg$signal_dimensions,abs(cfg$rho)<1,
    cfg$n_calibration>3L,cfg$T_calibration>0L,cfg$T_sim>0L,cfg$T_sim<10000L,
    cfg$B_perm>0L,cfg$ess_k>0L,cfg$checkpoint_every>0L,cfg$num_cores>=1L)
  grid <- expand.grid(n=cfg$n_values,n1=cfg$n1_values)
  # 固定设定编号与执行顺序分开；保留当前版本中已有设定的随机数编号。
  # n=3000 的编号仅用于兼容旧设定，不在本次默认网格中执行。
  setting_keys <- c("3000_50", "1000_30", "2000_30", "3000_30",
                    "1000_50", "2000_50", "1000_20", "2000_20")
  grid$id <- match(paste(grid$n,grid$n1,sep="_"),setting_keys)
  if (anyNA(grid$id)) stop("新增的 n/n1 组合需要在 setting_keys 末尾添加固定编号。")
  jobs <- cmp_jobs()
  n_methods <- length(unique(jobs$method))
  stopifnot(n_methods==5L,nrow(jobs)==10L,
    all(jobs$input==ifelse(grepl("^BIT-",jobs$method),"bit","full")))
  stopifnot(nrow(grid)>0L,!anyDuplicated(grid[,c("n","n1")]),
    all(grid$n<=3000L),all(grid$n1>=2L),
    all(cfg$s_multiplier*log(grid$n)*grid$n1<grid$n-grid$n1),
    all(cfg$s_multiplier*log(grid$n)*grid$n1>1),nrow(grid)<30L,
    cfg$seed>0,cfg$seed<100000000L)
  cores <- parallel::detectCores(logical=TRUE)
  cfg$requested_num_cores <- cfg$num_cores
  # 遵循显式进程数；detectCores 仅记录硬件信息，不把 18 再截断成物理核心数。
  cfg$num_cores <- as.integer(cfg$num_cores)
  message(sprintf("使用 %d 个 R 进程并行；每个检验内部单线程。",cfg$num_cores))
  dir.create(cfg$output_dir,recursive=TRUE,showWarnings=FALSE)
  cfg$output_dir <- normalizePath(cfg$output_dir,winslash="/",mustWork=TRUE)
  # 独立临时缓存避免读取旧的损坏缓存，也避免多个 R 会话共同写入。
  cache <- tempfile("bit_comparison_cpp_")
  checkpoint_dir <- file.path(cfg$output_dir,"checkpoints")
  raw_dir <- file.path(cfg$output_dir,"replications")
  dir.create(checkpoint_dir,showWarnings=FALSE)
  dir.create(raw_dir,showWarnings=FALSE)
  # 保存实际运行的函数和 C++ 源码；同目录续跑时不能混入不同算法/包版本。
  function_names <- c("cmp_seed",
    "cmp_X",
    "cmp_data",
    "cmp_distance",
    "cmp_within",
    "cmp_cross",
    "cmp_xi_once",
    "cmp_variance",
    "cmp_bit_stat",
    "cmp_ball",
    "cmp_test",
    "cmp_jobs",
    "cmp_one_test",
    "cmp_summary",
    "cmp_power_time_table",
    "cmp_write_tables",
    "cmp_publish_snapshot",
    "cmp_run")
  snapshot <- tempfile(fileext=".R")
  on.exit(unlink(snapshot),add=TRUE)
  dump(c("cmp_cpp_source",function_names),file=snapshot,envir=.GlobalEnv)
  source_md5 <- unname(tools::md5sum(snapshot))
  run_signature <- list(version="4.0-five-methods",source_md5=source_md5,
    settings=cfg[setdiff(names(cfg),c("T_sim","output_dir","checkpoint_every"))],
    R=as.character(getRversion()),platform=R.version$platform,
    Ball=as.character(utils::packageVersion("Ball")),
    Rcpp=as.character(utils::packageVersion("Rcpp")))
  signature_file <- file.path(checkpoint_dir,"run_signature.rds")
  if (file.exists(signature_file)) {
    if (!identical(readRDS(signature_file),run_signature))
      stop("设置、统计计算、R/包版本或核心数改变，请换 output_dir。")
  } else if (length(list.files(checkpoint_dir,pattern="[.]rds$"))) {
    stop("发现旧版本断点；请使用新的 output_dir，避免混合结果。")
  }
  saveRDS(run_signature,signature_file)
  file.copy(snapshot,file.path(cfg$output_dir,"implementation_snapshot.R"),overwrite=TRUE)
  saveRDS(cfg,file.path(cfg$output_dir,"config.rds"))
  capture.output(dput(cfg),file=file.path(cfg$output_dir,"config.txt"))
  write.csv(grid,file.path(cfg$output_dir,"settings.csv"),row.names=FALSE)
  write.csv(jobs,file.path(cfg$output_dir,"method_tasks.csv"),row.names=FALSE)
  message("编译 C++ 核心（主进程编译一次；Windows 需要 Rtools）……")
  cpp_build <- Rcpp::sourceCpp(code=cmp_cpp_source,cacheDir=cache,
                              showOutput=FALSE,env=.GlobalEnv)
  cpp_loader <- list.files(cpp_build$buildDirectory,pattern="[.]cpp[.]R$",full.names=TRUE)
  if (length(cpp_loader)!=1L) stop("未找到 C++ 编译生成的 R 加载文件。")
  cl <- NULL
  if (cfg$num_cores>1L) {
    cl <- parallel::makeCluster(cfg$num_cores)
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterExport(cl,c(function_names,"cmp_cpp_source"),envir=.GlobalEnv)
    invisible(parallel::clusterCall(cl,function(loader,rng_kind) {
      Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,
                 VECLIB_MAXIMUM_THREADS=1,BLIS_NUM_THREADS=1)
      if (requireNamespace("RhpcBLASctl",quietly=TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
      do.call(RNGkind,as.list(rng_kind))
      requireNamespace("Ball",quietly=TRUE)
      requireNamespace("Rcpp",quietly=TRUE)
      # 只读取已完成的加载文件和动态库，不再调用 sourceCpp 或写共享缓存。
      sys.source(loader,envir=.GlobalEnv)
      NULL
    },cpp_loader,cfg$rng_kind))
    message(sprintf("C++ 核心已加载到 %d 个工作进程。",cfg$num_cores))
  }
  apply_jobs <- function(ids,FUN,...) {
    if (is.null(cl)) lapply(ids,FUN,...) else parallel::parLapply(cl,ids,FUN,...)
  }

  # 保留 BIT 的独立 xi 预校准。该成本单独记录。
  xi_signature <- cfg[c("p","rho","n_calibration","T_calibration","block_size","seed","rng_kind")]
  xi_file <- file.path(checkpoint_dir,"xi.rds")
  if (file.exists(xi_file)) {
    calibration <- readRDS(xi_file)
    if (!identical(calibration$signature,xi_signature)) stop("xi 参数改变，请换 output_dir。")
  } else {
    message("独立预校准 xi：",cfg$T_calibration," 轮（不计算 size）。")
    start <- proc.time()[["elapsed"]]
    values <- apply_jobs(seq_len(cfg$T_calibration),cmp_xi_once,cfg=cfg)
    values <- do.call(rbind,values)
    calibration <- list(signature=xi_signature,xi=colMeans(values),values=values,
      seconds=proc.time()[["elapsed"]]-start,num_cores=cfg$num_cores)
    saveRDS(calibration,xi_file)
  }
  xi <- calibration$xi
  if (any(!is.finite(xi) | xi<=0)) stop("xi 校准不是正数，请检查校准设置。")
  xi_MCSE <- apply(calibration$values,2,sd)/sqrt(cfg$T_calibration)
  write.csv(data.frame(p=cfg$p,rho=cfg$rho,n_calibration=cfg$n_calibration,
    T_calibration=cfg$T_calibration,xi02_dcor=xi[["dcor"]],xi02_ipcor=xi[["ipcor"]],
    xi_MCSE_dcor=xi_MCSE[["dcor"]],xi_MCSE_ipcor=xi_MCSE[["ipcor"]],
    num_cores=calibration$num_cores,variance_source="independent_null_MC",
    shared_xi_setup_wall_sec=calibration$seconds),
    file.path(cfg$output_dir,"xi_calibration.csv"),row.names=FALSE)
  write.csv(data.frame(replication=seq_len(cfg$T_calibration),
    seed=cfg$seed+1000000000L+seq_len(cfg$T_calibration),calibration$values),
    file.path(cfg$output_dir,"xi_calibration_replications.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(cfg$output_dir,"sessionInfo.txt"))
  summaries <- list(); results <- NULL
  for (g_index in seq_len(nrow(grid))) {
    g <- grid[g_index,]
    setting <- sprintf("n%d_n1_%d",g$n,g$n1)
    dir.create(file.path(raw_dir,setting),showWarnings=FALSE)
    message(sprintf("\n设定 %d/%d：n=%d, n1=%d, p=%d, s=%.4f",
      g_index,nrow(grid),g$n,g$n1,cfg$p,cfg$s_multiplier*log(g$n)))
    for (j in seq_len(nrow(jobs))) {
      job <- jobs[j,]
      label <- paste(job$scenario,job$input,job$method,sep="_")
      signature <- list(run=run_signature,grid=g,job=job,xi=xi)
      checkpoint <- file.path(checkpoint_dir,paste0(setting,"_",label,".rds"))
      state <- list(signature=signature,rows=list(),simulation_wall_sec=0)
      if (file.exists(checkpoint)) {
        state <- readRDS(checkpoint)
        if (!identical(state$signature,signature))
          stop("模拟或核心数改变，请换 output_dir：",checkpoint)
        if (length(state$rows)>cfg$T_sim)
          stop("T_sim 小于已有轮数；请恢复原值或换 output_dir。")
      }
      if (job$scenario_id==2L) message(sprintf("比较 %d/%d：%s（%s 输入）",
        (g_index-1L)*n_methods+job$method_id,nrow(grid)*n_methods,job$method,job$input))
      message(sprintf("  Example %d：%d 次功效重复。",job$scenario_id-1L,cfg$T_sim))
      # 第 1 轮在主进程串行运行，其他 workers 空闲；该轮同时计入 power。
      # 因此每个方法/设定/例子恰好 T_sim 次检验，没有额外的计时重复。
      if (length(state$rows)==0L) {
        start <- proc.time()[["elapsed"]]
        state$rows[[1L]] <- cmp_one_test(1L,g,job,cfg,xi)
        state$simulation_wall_sec <- proc.time()[["elapsed"]]-start
        saveRDS(state,checkpoint)
      }
      message(sprintf("单次完整检验：%.4f 秒；已有 %d/%d 轮。",
        state$rows[[1L]]$test_sec,length(state$rows),cfg$T_sim))
      todo <- seq_len(cfg$T_sim)
      todo <- todo[todo>length(state$rows)]
      completed_now <- 0L; elapsed_now <- 0
      if (length(todo)) for (offset in seq.int(1L,length(todo),by=cfg$num_cores)) {
        ids <- todo[offset:min(length(todo),offset+cfg$num_cores-1L)]
        start <- proc.time()[["elapsed"]]
        batch <- apply_jobs(ids,cmp_one_test,g=g,job=job,cfg=cfg,xi=xi)
        batch_sec <- proc.time()[["elapsed"]]-start
        state$rows[ids] <- batch
        state$simulation_wall_sec <- state$simulation_wall_sec+batch_sec
        completed_now <- completed_now+length(ids); elapsed_now <- elapsed_now+batch_sec
        done <- length(state$rows); remaining <- cfg$T_sim-done
        if (done%%cfg$checkpoint_every<length(ids) || remaining==0L) saveRDS(state,checkpoint)
        fill <- floor(24*done/cfg$T_sim)
        cat(sprintf("\r[%s%s] 已完成 %d/%d；还剩 %d 轮；预计 %.1f 分钟    ",
          strrep("=",fill),strrep(" ",24-fill),done,cfg$T_sim,remaining,
          elapsed_now/completed_now*remaining/60))
        flush.console()
      }
      cat("\n")
      raw <- do.call(rbind,state$rows)
      write.csv(raw,file.path(raw_dir,setting,paste0(label,".csv")),row.names=FALSE)
      row <- cmp_summary(raw,state$simulation_wall_sec,cfg)
      summaries[[length(summaries)+1L]] <- row
      results <- cmp_write_tables(summaries,cfg)
      message(sprintf("power(alpha=0.05)=%.4f；%d 轮实际计算耗时 %.2f 秒。",
        row$power_05,cfg$T_sim,row$power_simulation_wall_sec))
    }
    if (g_index==2L)
      cmp_publish_snapshot(results,cfg,"results_first_two")
    if (g_index %% length(cfg$n_values)==0L) {
      cmp_publish_snapshot(results[results$n1==g$n1,,drop=FALSE],cfg,
        paste0("results_n1_",g$n1),show=TRUE)
      if (g_index<nrow(grid)) message("当前 n1 的结果已输出；程序继续执行其余设定。")
    }
  }
  all_results <- do.call(rbind,summaries)
  # 每个设定包含五种方法，两个 Example 的时间分别保存并汇总。
  write.csv(data.frame(T_sim=cfg$T_sim,B_perm=cfg$B_perm,num_cores=cfg$num_cores,
    requested_num_cores=cfg$requested_num_cores,logical_cores_detected=cores,
    method_setting_groups=nrow(unique(all_results[,c("n","n1","method")])),
    unique_method_scenario_batches=nrow(all_results),
    completed_hypothesis_tests=sum(all_results$n_rep),
    cumulative_power_simulation_wall_sec=sum(all_results$power_simulation_wall_sec),
    shared_xi_setup_wall_sec=calibration$seconds,
    script_wall_sec_this_run=proc.time()[["elapsed"]]-run_start),
    file.path(cfg$output_dir,"overall_runtime.csv"),row.names=FALSE)
  writeLines(c(
    "2 个 n（1000、2000）× 3 个 n1（20、30、50）× 5 种方法，共 30 组比较；每组包含 Example 1 和 Example 2。",
    "BIT-dcov、BIT-IPcov 使用 Bernoulli controls 子样本；ESS-NN、BD、MMD 使用全部观测。",
    "默认每个 Example 的功效重复 T_sim=1000；竞争方法每次检验 B_perm=1000 次置换。",
    "BIT 使用原来的独立 xi 预校准和正态右尾拒绝域，target=s*n1，s=2*log(n)。",
    "power_time_summary.csv：最终 30 行，每行含两个 Example 的 power、各自时间及合计时间。",
    "power_by_example.csv：按 Example 分开保存的 60 个批次汇总。",
    "results_first_two.csv 与同名数据框：n1=20 时前两个样本量的 10 行结果；完成后自动继续其余设定。",
    "results_n1_20.csv、results_n1_30.csv、results_n1_50.csv 与同名数据框：每个 n1 下两个样本量的 10 行结果。",
    "total_time_sec 为两个 Example 的实测计算墙钟时间之和；单次检验和预校准成本另行记录。",
    "replications/ 保存每次检验结果和时间；checkpoints/ 支持同配置续跑。",
    "不执行全样本 RIT、等比例抽样比较或相同观测比较；不计算 size 或 size-adjusted power。"
  ),file.path(cfg$output_dir,"README.txt"),useBytes=TRUE)
  cat("\n全部五方法比较完成：\n")
  print(results[,c("n","n1","method","power_example1","power_example2",
    "time_example1_sec","time_example2_sec","total_time_sec")],digits=5,row.names=FALSE)
  invisible(results)
}


if (!isTRUE(getOption("bit_comparison.functions_only",FALSE))) {
  comparison_results <- cmp_run(modifyList(cmp_config,getOption("bit_comparison.config",list())))
  power_time_summary <- comparison_results
}
