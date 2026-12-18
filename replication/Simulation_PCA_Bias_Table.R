###############################################################################
#  Replication code: Appendix table "Bias of FFR and PCA slope estimators"
#
#  DGP 1 (homoskedastic u) and DGP 2 (heteroskedastic u, sd = sqrt(f_{1t}^2)),
#  T in {50, 100, 500, 1000, 2000, 5000}, 5000 Monte Carlo repetitions, 200 grid points.
#
#  Design: dominant non-predictive remainder,
#     X_jt(s) = sum_{l<=K} f_ljt v_l(s) + sum_{l=K+1}^{M} e_ljt v_l(s),
#  with M = 25 (22 remainder functions) and e_ljt ~ N(0, sigma2_eps = 2).
#
#  Estimators of beta_j (all with a joint OLS regression of Y on an intercept
#  and K or L components of X_1 and X_2):
#     FFR:           K = 3 eigenfunctions of D_hat_j (cross-covariance based)
#     PCA(L=3):      L = K = 3 leading eigenfunctions of the covariance of X_j
#     PCA(CPV 95%):  smallest L with cumulative explained variance >= 95%
#
#  Output: PCA_comp_sim_results/Simul_<DGP>.RData
#  (bias_result_ffr1, bias_result_pca3_1, bias_result_cpv1, ... for j = 1, 2,
#   dimension 200 x 200 x 4; L_cpv1, L_cpv2, dimension 1 x 1 x 4),
#  and the filled LaTeX table (printed and written to PCA_comp_sim_results/).
#
#  Base R only (package 'parallel' ships with R).
###############################################################################

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
nsimul     <- 5000
K          <- 3
M          <- 25         # X uses Fourier functions v_1..v_M; remainder on v_{K+1}..v_M
sigma2_eps <- 2          # variance of the remainder coefficients e_ljt
cpv_level  <- 0.95       # threshold of the CPV rule for PCA
n_grid     <- 200
T.blocks   <- list(c(50, 100), c(500, 1000), c(2000, 5000))
dgps       <- c("homo", "hetero")
chunk_size <- 250        # repetitions per parallel job (any value gives identical results)
n_cores    <- max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)
out_dir    <- "PCA_comp_sim_results"

T.vec <- unlist(T.blocks)
dir.create(out_dir, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)       # absolute path, also valid inside parallel workers

## ---------------------------------------------------------------------------
## 1. Grid and functions
## ---------------------------------------------------------------------------
Y.grid <- 1:n_grid; X.grid <- 1:n_grid
Y.gridlength <- length(Y.grid)
X.gridlength <- length(X.grid)
Y.range <- c(0, ((Y.gridlength - 1) / Y.gridlength))
X.range <- c(0, ((X.gridlength - 1) / X.gridlength))
Y.grid <- seq(Y.range[1], Y.range[2], length.out = Y.gridlength)
X.grid <- seq(X.range[1], X.range[2], length.out = X.gridlength)

fourier.basis <- function(evalgrid, nbasis){
  basis <- matrix(NA, length(evalgrid), nbasis)
  for(k in 1:nbasis){
    if(k==1){
      basis[,k] <- rep(1, length(evalgrid))
    }else{
      if(k%%2 == 0){
        basis[,k] <- sqrt(2)*sin(2*(k/2)*pi*evalgrid)
      }else{
        basis[,k] <- sqrt(2)*cos(2*floor(k/2)*pi*evalgrid)
      }
    }
  }
  return(basis)
}

bernstein.basis <- function(nbasis, order, evalgrid){
  if (nbasis > order)  stop(
    "Number of basis functions must be smaller or equal than the polynomial order.")
  basis <- matrix(NA, length(evalgrid), nbasis)
  for(k in 1:nbasis){
    basis[,k] <- choose(order, k)*evalgrid^k*(1-evalgrid)^(order-k)
  }
  return(basis)
}

rand.biv.beta <- function(Y.grid, X.grid, K, sv = rep(1, K), seed){
  if (length(sv) != K || any(sv <= 0)) stop("'sv' must hold K positive singular values")
  Y.basis <- fourier.basis(Y.grid, K)
  X.basis <- fourier.basis(X.grid, K)
  set.seed(seed)
  A   <- matrix(rnorm(K * K), K, K)                  # random orthogonal rotations
  svd_A <- svd(A)
  A_K <- svd_A$u %*% diag(sv, K) %*% t(svd_A$v)      # singular values = sv exactly
  Y.basis %*% A_K %*% t(X.basis)
}

# Row-replication of a vector: identical to pracma::repmat(v, n, 1)
rep_rows <- function(v, n) matrix(v, n, length(v), byrow = TRUE)

# Normalise columns to unit L2 norm on the grid
l2_normalise <- function(V) V / rep(sqrt(colMeans(V^2)), each = nrow(V))

## ---------------------------------------------------------------------------
## 2. True coefficient functions and fixed design objects
## ---------------------------------------------------------------------------
beta1_rs <- rand.biv.beta(Y.grid, X.grid, K, seed = 4568)
beta2_rs <- rand.biv.beta(Y.grid, X.grid, K, seed = 505)
rng_start <- .Random.seed

if (!identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
  stop("Default RNG kinds (Mersenne-Twister / Inversion) are required for replication.")

full.basis.X <- fourier.basis(X.grid, M)
psi1 <- full.basis.X[, 1:K]
psi2 <- full.basis.X[, 1:K]
t_psi1 <- t(psi1); t_psi2 <- t(psi2)
t_e_basis <- t(full.basis.X[, (K+1):M])
t_bern    <- t(bernstein.basis(2*K, (2*K+1), Y.grid))
beta1_r <- matrix(NA, Y.gridlength, K)
beta2_r <- matrix(NA, Y.gridlength, K)
for (l in 1:K) {
  beta1_r[,l] <- rowMeans(beta1_rs * rep_rows(as.matrix(psi1)[,l], Y.gridlength))
  beta2_r[,l] <- rowMeans(beta2_rs * rep_rows(as.matrix(psi2)[,l], Y.gridlength))
}
t_beta1_r <- t(beta1_r); t_beta2_r <- t(beta2_r)

# Number of U(0,1) draws one repetition consumes for a T-block:
# (2M + 2K)*T normals per T (factors 2KT, X errors 2(M-K)T, u 2KT), 2 uniforms per normal.
unif_per_rep <- function(T.block) 2 * (2 * M + 2 * K) * sum(T.block)

## ---------------------------------------------------------------------------
## 3. Estimators
## ---------------------------------------------------------------------------
# Leading eigenfunctions of the FFR operator D_hat = C_hat C_hat^*
ffr_basis <- function(Xc, Yc, L) {
  C_hat <- crossprod(Xc, Yc) / nrow(Xc)
  D_hat <- C_hat %*% t(C_hat) / ncol(Yc)
  l2_normalise(eigen(D_hat, symmetric = TRUE)$vectors[, 1:L, drop = FALSE])
}

# Eigendecomposition of the sample covariance operator (eigenfunctions L2-normalised)
pca_eig <- function(Xc) {
  ed <- eigen(crossprod(Xc) / nrow(Xc), symmetric = TRUE)
  list(values = pmax(ed$values, 0), phi = l2_normalise(ed$vectors))
}

# Smallest L whose cumulative share of explained variance reaches 'level'
cpv_L <- function(values, level) which(cumsum(values) / sum(values) >= level - 1e-12)[1]

# Joint OLS of Y on an intercept and the scores <X_jt, b_jl>, l = 1..ncol(bases[[j]]);
# returns the list of slope surfaces beta_j(r,s) (n_r x n_s)
basis_regression <- function(Xc_list, bases, Y, n_s) {
  J   <- length(Xc_list)
  Z   <- cbind(1, do.call(cbind, lapply(1:J, function(j) Xc_list[[j]] %*% bases[[j]] / n_s)))
  B   <- solve(crossprod(Z), crossprod(Z, Y))
  idx <- cumsum(c(1, vapply(bases, ncol, numeric(1))))
  lapply(1:J, function(j) t(B[(idx[j] + 1):idx[j + 1], , drop = FALSE]) %*% t(bases[[j]]))
}

## ---------------------------------------------------------------------------
## 4. One repetition for one T
## ---------------------------------------------------------------------------
simulate_once <- function(Tn, dgp) {
  n_s <- X.gridlength

  # ---- DGP (identical order of random draws) ----
  factor.draws1 <- matrix(rnorm(n = Tn*K, 0, 1), Tn, K)
  factor.draws2 <- matrix(rnorm(n = Tn*K, 0, 1), Tn, K)

  CC.func1 <- factor.draws1 %*% t_psi1
  CC.func2 <- factor.draws2 %*% t_psi2
  e.draws1 <- matrix(rnorm(n = Tn*(M-K), 0, sqrt(sigma2_eps)), Tn, M-K)
  e.draws2 <- matrix(rnorm(n = Tn*(M-K), 0, sqrt(sigma2_eps)), Tn, M-K)
  e.func1 <- e.draws1 %*% t_e_basis
  e.func2 <- e.draws2 %*% t_e_basis
  X1 <- CC.func1 + e.func1
  X2 <- CC.func2 + e.func2

  if (dgp == "homo") {
    u.draws <- matrix(rnorm(n = Tn*2*K, 0, 1), Tn, 2*K)
  } else {
    u.draws <- matrix(NA, Tn, 2*K)
    for (c in 1:(2*K)) u.draws[,c] <- rnorm(n = Tn, mean = 0, sd = sqrt(factor.draws1[,1]^2))
  }
  u.func <- u.draws %*% t_bern

  pred.component1 <- factor.draws1[,1:K] %*% t_beta1_r
  pred.component2 <- factor.draws2[,1:K] %*% t_beta2_r
  alpha <- rep(0, Y.gridlength)
  Y <- alpha + pred.component1 + pred.component2 + u.func

  # ---- Estimation ----
  Yc <- Y - rep_rows(colMeans(Y), Tn)
  Xc_list <- list(X1 - rep_rows(colMeans(X1), Tn), X2 - rep_rows(colMeans(X2), Tn))

  # FFR
  ffr <- basis_regression(Xc_list, lapply(Xc_list, ffr_basis, Yc = Yc, L = K), Y, n_s)

  # PCA(L = K) and PCA(CPV)
  eig_list <- lapply(Xc_list, pca_eig)
  L_cpv    <- vapply(eig_list, function(e) cpv_L(e$values, cpv_level), numeric(1))
  pca3 <- basis_regression(Xc_list, lapply(eig_list, function(e) e$phi[, 1:K, drop = FALSE]), Y, n_s)
  cpv  <- basis_regression(Xc_list, lapply(1:2, function(j)
            eig_list[[j]]$phi[, seq_len(L_cpv[j]), drop = FALSE]), Y, n_s)

  list(f1 = ffr[[1]],  f2 = ffr[[2]],
       p1 = pca3[[1]], p2 = pca3[[2]],
       c1 = cpv[[1]],  c2 = cpv[[2]],
       L_cpv = L_cpv)
}

## ---------------------------------------------------------------------------
## 5. One job = repetitions s_from..s_to of one (DGP, T-block)
##    Returns sums over repetitions.
## ---------------------------------------------------------------------------
run_job <- function(job) {
  T.block <- job$T.block; nT <- length(T.block)
  file <- file.path(out_dir, sprintf("job_%s_T%s_s%05d-%05d.rds", job$dgp,
                                     paste(T.block, collapse = "-"), job$s_from, job$s_to))
  if (file.exists(file)) return(readRDS(file))

  # Start from the fixed RNG state and skip earlier repetitions
  assign(".Random.seed", rng_start, envir = globalenv())
  n_skip <- unif_per_rep(T.block) * (job$s_from - 1)
  while (n_skip > 0) { m <- min(n_skip, 1e7); invisible(runif(m)); n_skip <- n_skip - m }

  acc <- list()
  for (nm in c("bias_result_ffr1", "bias_result_ffr2", "bias_result_pca3_1",
               "bias_result_pca3_2", "bias_result_cpv1", "bias_result_cpv2"))
    acc[[nm]] <- array(0, dim = c(Y.gridlength, X.gridlength, nT))
  for (nm in c("L_cpv1", "L_cpv2")) acc[[nm]] <- array(0, dim = c(1, 1, nT))

  for (s in job$s_from:job$s_to) {
    if (s == job$s_from) seed_before <- get(".Random.seed", envir = globalenv())
    for (i in seq_len(nT)) {
      Tn <- T.block[i]
      o <- tryCatch(simulate_once(Tn, job$dgp), error = function(e)
        stop(sprintf("DGP '%s', T = %d, repetition %d: %s", job$dgp, Tn, s,
                     conditionMessage(e)), call. = FALSE))
      if (!all(vapply(o, function(x) all(is.finite(x)), logical(1))))
        stop(sprintf("DGP '%s', T = %d, repetition %d: non-finite estimates",
                     job$dgp, Tn, s), call. = FALSE)
      acc$bias_result_ffr1[,,i]   <- acc$bias_result_ffr1[,,i]   + (o$f1 - beta1_rs)
      acc$bias_result_ffr2[,,i]   <- acc$bias_result_ffr2[,,i]   + (o$f2 - beta2_rs)
      acc$bias_result_pca3_1[,,i] <- acc$bias_result_pca3_1[,,i] + (o$p1 - beta1_rs)
      acc$bias_result_pca3_2[,,i] <- acc$bias_result_pca3_2[,,i] + (o$p2 - beta2_rs)
      acc$bias_result_cpv1[,,i]   <- acc$bias_result_cpv1[,,i]   + (o$c1 - beta1_rs)
      acc$bias_result_cpv2[,,i]   <- acc$bias_result_cpv2[,,i]   + (o$c2 - beta2_rs)
      acc$L_cpv1[,,i] <- acc$L_cpv1[,,i] + o$L_cpv[1]
      acc$L_cpv2[,,i] <- acc$L_cpv2[,,i] + o$L_cpv[2]
    }
    if (s == job$s_from) {   # sanity check of the fixed RNG consumption per repetition
      seed_after <- get(".Random.seed", envir = globalenv())
      assign(".Random.seed", seed_before, envir = globalenv())
      invisible(runif(unif_per_rep(T.block)))
      if (!identical(seed_after, get(".Random.seed", envir = globalenv())))
        stop("Unexpected RNG consumption; chunking would not replicate the sequential run.")
    }
  }
  res <- list(dgp = job$dgp, T.block = T.block, n = job$s_to - job$s_from + 1, acc = acc)
  saveRDS(res, file)
  cat(format(Sys.time(), "%H:%M:%S"), " done: ", basename(file), "\n", sep = "",
      file = file.path(out_dir, "progress.log"), append = TRUE)
  res
}

# Returns the job result, or the error message as a character string, so that
# every failing job is reported and not only the first one.
safe_run_job <- function(job) tryCatch(run_job(job), error = function(e) conditionMessage(e))

## ---------------------------------------------------------------------------
## 6. Run all jobs (parallel over chunks; results identical for any n_cores)
## ---------------------------------------------------------------------------
starts <- seq(1, nsimul, by = chunk_size)
jobs <- list()
for (dgp in dgps) for (b in seq_along(T.blocks)) for (s0 in starts)
  jobs[[length(jobs) + 1]] <- list(dgp = dgp, T.block = T.blocks[[b]],
                                   s_from = s0, s_to = min(s0 + chunk_size - 1, nsimul))
jobs <- jobs[order(-sapply(jobs, function(j) sum(j$T.block)))]  # long jobs first

cat(sprintf("Running %d jobs on %d core(s); finished jobs are listed in %s\n",
            length(jobs), n_cores, file.path(out_dir, "progress.log")))
cat("Finished jobs are cached in", out_dir, "- delete that folder after changing the code.\n")
t_start <- Sys.time()
if (n_cores > 1) {
  # One BLAS thread per worker: with an optimised multithreaded BLAS, n_cores
  # workers x several threads each would compete for the same cores.
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1")
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, c(
    "K", "M", "sigma2_eps", "cpv_level", "Y.gridlength", "X.gridlength", "out_dir",
    "beta1_rs", "beta2_rs", "rng_start", "t_psi1", "t_psi2", "t_e_basis", "t_bern",
    "t_beta1_r", "t_beta2_r", "rep_rows", "l2_normalise", "unif_per_rep",
    "ffr_basis", "pca_eig", "cpv_L", "basis_regression",
    "simulate_once", "run_job", "safe_run_job"))
  results <- parallel::parLapplyLB(cl, jobs, safe_run_job)
  parallel::stopCluster(cl)
} else {
  results <- lapply(seq_along(jobs), function(i) {
    cat(sprintf("  job %d/%d\n", i, length(jobs))); safe_run_job(jobs[[i]]) })
}
failed <- vapply(results, is.character, logical(1))
if (any(failed)) {
  cat("\n", sum(failed), " of ", length(jobs), " jobs failed:\n", sep = "")
  cat(paste0("  ", unique(unlist(results[failed]))), sep = "\n")
  stop("Some jobs failed (see above). Finished jobs are cached in ", out_dir,
       "; rerunning the script only repeats the failed ones.", call. = FALSE)
}
cat("Finished in", format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), "\n")

## ---------------------------------------------------------------------------
## 7. Combine: averages over repetitions, dimension (200 x 200 or 1 x 1) x length(T.vec)
## ---------------------------------------------------------------------------
final <- list()
for (dgp in dgps) {
  out <- list()
  for (b in seq_along(T.blocks)) {
    sel <- Filter(function(r) r$dgp == dgp && identical(r$T.block, T.blocks[[b]]), results)
    stopifnot(sum(sapply(sel, `[[`, "n")) == nsimul)
    iT <- match(T.blocks[[b]], T.vec)
    for (nm in names(sel[[1]]$acc)) {
      s_nm <- Reduce(`+`, lapply(sel, function(r) r$acc[[nm]])) / nsimul
      if (is.null(out[[nm]])) out[[nm]] <- array(0, dim = c(dim(s_nm)[1:2], length(T.vec)))
      out[[nm]][,,iT] <- s_nm
    }
  }
  final[[dgp]] <- out
  env <- list2env(c(out, list(T.vec = T.vec, M = M, sigma2_eps = sigma2_eps,
                              cpv_level = cpv_level)))
  save(list = ls(env), envir = env, file = file.path(out_dir, sprintf("Simul_%s.RData", dgp)))
}

## ---------------------------------------------------------------------------
## 8. LaTeX table (beta_1: grid average of the absolute pointwise bias)
## ---------------------------------------------------------------------------
fmt  <- function(x, d = 3) sprintf(paste0("%.", d, "f"), x)
abs_mean <- function(x) mean(abs(x))
row_tex <- function(label, nm, f = abs_mean, d = 3) {
  v <- unlist(lapply(dgps, function(dgp)
    sapply(seq_along(T.vec), function(i) f(final[[dgp]][[nm]][,,i]))))
  paste0("        ", label, " & ", paste(fmt(v, d), collapse = " & "), " \\\\")
}

nT  <- length(T.vec)
nc  <- 2 * nT + 1                                  # label column + T values of both DGPs
tex <- c(
  "\\begin{table}[htbp]",
  "    \\centering",
  "    \\small",
  "    \\setlength{\\tabcolsep}{3pt}",
  "    \\caption{Average absolute bias of the estimators for $\\beta_1(r,s)$ with a dominant non-predictive remainder.}",
  "    \\label{ta:fpca.comparison}",
  sprintf("    \\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l*{%d}{c}@{}}", 2 * nT),
  "        \\toprule",
  sprintf("        & \\multicolumn{%d}{c}{DGP 1: Homoskedastic} & \\multicolumn{%d}{c}{DGP 2: Heteroskedastic} \\\\",
          nT, nT),
  sprintf("        \\cmidrule(lr){2-%d} \\cmidrule(l){%d-%d}", nT + 1, nT + 2, nc),
  paste0("        $T$ & ", paste(rep(T.vec, 2), collapse = " & "), " \\\\"),
  "        \\midrule",
  sprintf("        \\multicolumn{%d}{@{}l@{}}{\\textit{Bias}} \\\\", nc),
  row_tex("FFR",       "bias_result_ffr1"),
  row_tex("FPCA($L$)", "bias_result_pca3_1"),
  row_tex("FPCA(CPV)", "bias_result_cpv1"),
  "        \\midrule",
  sprintf("        \\multicolumn{%d}{@{}l@{}}{\\textit{Selected number of components}} \\\\", nc),
  row_tex("CPV 95\\%", "L_cpv1", f = function(x) x, d = 1),
  "        \\bottomrule",
  "    \\end{tabular*}",
  "\\end{table}")
writeLines(tex, file.path(out_dir, "table_simu_pca.tex"))
cat("\n", tex, sep = "\n")
