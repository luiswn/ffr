###############################################################################
#  Replication code: Figure "Functional eigenvalue difference test applied to
#  X_{1t}(s) for different numbers of relevant factors K"
#  (Online Appendix, Figures/ED_Simul_Performance.pdf)
#
#  DGP of the simulation design with one functional regressor X_1 and
#  K in {3, 5, 7} relevant factors, T in {10, 20, 50, 100, ..., 500},
#  5000 Monte Carlo repetitions, 200 grid points, gamma = 1.
#
#  The ED estimator is the one implemented in fed() / fed_prepare() /
#  fed_select() of the package (flm_functions.R):
#    C_hat = T^-1 sum_t (X_t - X_bar)(Y_t - Y_bar)',  D_hat = C_hat C_hat' / n_Y
#    lambda_l   = eigenvalues of D_hat, normalised to the integral scale
#    sigma_X^2  = mean((X_t(s) - X_bar(s))^2),  sigma_Y^2 analogous
#    G(lambda_l) = 2/pi * atan( gamma * T/log(T) * lambda_l / (sigma_X^2 sigma_Y^2) )
#    g = (1, G(lambda_1), ..., G(lambda_n)),  K_hat = argmax_{l >= 0} (g_l - g_{l+1})
#  so K_hat = 0 (no predictive factor) is possible.
#
#  Output: sim_results/Simul_ED.RData  (ED.results: per K the share of correctly,
#          under- and overestimated K and all K_hat draws, nsim x length(T.vec)),
#          sim_results/ED_Simul_Performance.pdf, and a summary table printed
#          to the console.
#
#  Base R only (package 'parallel' ships with R).
###############################################################################

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
nsim       <- 1000
K.vec      <- c(3, 5, 7)
T.vec      <- c(10, 20, 50, seq(100, 1000, by = 100))
gamma      <- 1          # ED tuning parameter (default of fed())
n_grid     <- 200
beta_seed  <- 4568       # seed of the coefficient function beta(r,s)
chunk_size <- 250        # repetitions per parallel job (any value gives identical results)
n_cores    <- max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)
out_dir    <- "ED_sim_results"

dir.create(out_dir, showWarnings = FALSE)
out_dir   <- normalizePath(out_dir)       # absolute path, also valid inside parallel workers
cache_dir <- file.path(out_dir, "ED_jobs")
dir.create(cache_dir, showWarnings = FALSE)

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

## ---------------------------------------------------------------------------
## 2. ED estimator (identical computations to fed_prepare() + fed_select())
## ---------------------------------------------------------------------------
ed_estimate <- function(X_mat, Y, gamma) {
  T <- nrow(X_mat)
  X_bar <- colMeans(X_mat)
  Y_bar <- colMeans(Y)
  Xc <- X_mat - rep_rows(X_bar, T)
  Yc <- Y - rep_rows(Y_bar, T)

  # Cross-covariance and eigendecomposition of D_hat = C_hat C_hat' / n_Y
  C_hat <- t(Xc) %*% Yc / T
  D_hat <- C_hat %*% t(C_hat) / ncol(Y)
  eigendecomp <- eigen(D_hat, symmetric = TRUE)
  psi_hat <- as.matrix(eigendecomp$vectors)
  lambda_hat <- eigendecomp$values

  # Normalise eigenvectors to unit L2 norm on [0,1]; eigenvalues accordingly
  norm <- sqrt(colMeans(psi_hat^2))
  lambda_hat <- lambda_hat * norm^2

  # Scale constants (variances, not standard deviations)
  gscale_X <- mean(Xc^2)
  gscale_Y <- mean(Yc^2)

  # Transformed eigenvalues with g_0 = 1 and the eigenvalue-difference rule
  g <- c(1, (2/pi*atan(gamma*(T/log(T))*lambda_hat/(gscale_X * gscale_Y))))
  which.max(g[-length(g)] - g[-1]) - 1
}

## ---------------------------------------------------------------------------
## 3. Fixed design objects for every K
## ---------------------------------------------------------------------------
if (!identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
  stop("Default RNG kinds (Mersenne-Twister / Inversion) are required for replication.")

design <- lapply(K.vec, function(K) {
  # rand.biv.beta() sets the seed; the Monte Carlo draws for this K continue
  # the random number stream from there (as in the original sequential run).
  beta_rs   <- rand.biv.beta(Y.grid, X.grid, K, seed = beta_seed)
  rng_start <- get(".Random.seed", envir = globalenv())
  full.basis.X <- fourier.basis(X.grid, 3*K)
  psi    <- full.basis.X[, 1:K, drop = FALSE]
  beta_r <- matrix(NA, Y.gridlength, K)
  for (l in 1:K) beta_r[, l] <- rowMeans(beta_rs * rep_rows(psi[, l], Y.gridlength))
  list(K         = K,
       rng_start = rng_start,
       t_psi     = t(psi),                                       # factors -> X
       t_e_basis = t(full.basis.X[, (K+1):(3*K), drop = FALSE]), # errors  -> X
       t_bern    = t(bernstein.basis(2*K, (2*K+1), Y.grid)),     # errors  -> Y
       t_beta_r  = t(beta_r))                                    # factors -> Y
})
names(design) <- paste0("K=", K.vec)

# Number of U(0,1) draws one repetition consumes: 5*K*T normals
# (factors K*T, X errors 2*K*T, u 2*K*T), 2 uniforms per normal.
unif_per_rep <- function(K, Tn) 2 * 5 * K * Tn

## ---------------------------------------------------------------------------
## 4. One repetition for one (K, T)
## ---------------------------------------------------------------------------
simulate_once <- function(d, Tn) {
  K <- d$K
  # ---- DGP (same order of random draws as the original code) ----
  factor.draws1 <- matrix(rnorm(n = Tn*K,   0, 1), Tn, K)
  e.draws1      <- matrix(rnorm(n = Tn*2*K, 0, 0.5), Tn, 2*K)
  u.draws       <- matrix(rnorm(n = Tn*2*K, 0, 1), Tn, 2*K)

  X1 <- factor.draws1 %*% d$t_psi + e.draws1 %*% d$t_e_basis
  Y  <- factor.draws1 %*% d$t_beta_r + u.draws %*% d$t_bern     # intercept alpha = 0

  # ---- ED estimator ----
  ed_estimate(X1, Y, gamma)
}

## ---------------------------------------------------------------------------
## 5. One job = repetitions s_from..s_to of one (K, T)
## ---------------------------------------------------------------------------
run_job <- function(job) {
  d <- design[[job$iK]]
  file <- file.path(cache_dir, sprintf("ed_K%d_T%d_gamma%s_n%d_s%05d-%05d.rds", d$K, job$Tn,
                                       format(gamma), nsim, job$s_from, job$s_to))
  if (file.exists(file)) return(readRDS(file))

  assign(".Random.seed", job$seed, envir = globalenv())
  K_hat <- integer(job$s_to - job$s_from + 1)
  for (s in job$s_from:job$s_to) {
    if (s == job$s_from) seed_before <- get(".Random.seed", envir = globalenv())
    K_hat[s - job$s_from + 1] <- tryCatch(as.integer(simulate_once(d, job$Tn)), error = function(e)
      stop(sprintf("K = %d, T = %d, repetition %d: %s", d$K, job$Tn, s,
                   conditionMessage(e)), call. = FALSE))
    if (s == job$s_from) {   # sanity check of the fixed RNG consumption per repetition
      seed_after <- get(".Random.seed", envir = globalenv())
      assign(".Random.seed", seed_before, envir = globalenv())
      invisible(runif(unif_per_rep(d$K, job$Tn)))
      if (!identical(seed_after, get(".Random.seed", envir = globalenv())))
        stop("Unexpected RNG consumption; chunking would not replicate the sequential run.")
    }
  }
  res <- list(iK = job$iK, Tn = job$Tn, s_from = job$s_from, s_to = job$s_to, K_hat = K_hat)
  saveRDS(res, file)
  cat(format(Sys.time(), "%H:%M:%S"), " done: ", basename(file), "\n", sep = "",
      file = file.path(cache_dir, "progress.log"), append = TRUE)
  res
}

# Returns the job result, or the error message as a character string, so that
# every failing job is reported and not only the first one.
safe_run_job <- function(job) tryCatch(run_job(job), error = function(e) conditionMessage(e))

## ---------------------------------------------------------------------------
## 6. Jobs and their RNG start states
##
##    The original code runs, for every K, all repetitions of T.vec[1], then
##    all of T.vec[2], ... on one random number stream. Walking this stream
##    once and recording the state at the start of every chunk lets each job
##    start exactly where the sequential run would be.
## ---------------------------------------------------------------------------
advance_rng <- function(n) {
  while (n > 0) { m <- min(n, 1e7); invisible(runif(m)); n <- n - m }
}

starts <- seq(1, nsim, by = chunk_size)
jobs <- list()
for (iK in seq_along(design)) {
  assign(".Random.seed", design[[iK]]$rng_start, envir = globalenv())
  for (Tn in T.vec) for (s0 in starts) {
    s1 <- min(s0 + chunk_size - 1, nsim)
    jobs[[length(jobs) + 1]] <- list(iK = iK, Tn = Tn, s_from = s0, s_to = s1,
                                     seed = get(".Random.seed", envir = globalenv()))
    advance_rng(unif_per_rep(design[[iK]]$K, Tn) * (s1 - s0 + 1))
  }
}
jobs <- jobs[order(-sapply(jobs, function(j) j$Tn * design[[j$iK]]$K))]  # long jobs first

## ---------------------------------------------------------------------------
## 7. Run all jobs (parallel over chunks; results identical for any n_cores)
## ---------------------------------------------------------------------------
cat(sprintf("Running %d jobs on %d core(s); finished jobs are listed in %s\n",
            length(jobs), n_cores, file.path(cache_dir, "progress.log")))
cat("Finished jobs are cached in", cache_dir, "- delete that folder after changing the code.\n")
t_start <- Sys.time()
if (n_cores > 1) {
  # One BLAS thread per worker: with an optimised multithreaded BLAS, n_cores
  # workers x several threads each would compete for the same cores.
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1")
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, c(
    "nsim", "gamma", "cache_dir", "design", "rep_rows", "unif_per_rep",
    "ed_estimate", "simulate_once", "run_job", "safe_run_job"))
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
  stop("Some jobs failed (see above). Finished jobs are cached in ", cache_dir,
       "; rerunning the script only repeats the failed ones.", call. = FALSE)
}
cat("Finished in", format(round(difftime(Sys.time(), t_start, units = "mins"), 1)), "\n")

## ---------------------------------------------------------------------------
## 8. Combine: per K the matrix of K_hat (nsim x length(T.vec)) and shares
## ---------------------------------------------------------------------------
ED.results <- list()
for (iK in seq_along(design)) {
  K <- design[[iK]]$K
  K_hat <- matrix(NA_integer_, nsim, length(T.vec), dimnames = list(NULL, paste0("T=", T.vec)))
  for (r in Filter(function(r) r$iK == iK, results))
    K_hat[r$s_from:r$s_to, match(r$Tn, T.vec)] <- r$K_hat
  stopifnot(!anyNA(K_hat))
  ED.results[[paste0("K=", K)]] <- list(
    correct.factors = colMeans(K_hat == K),
    under.factors   = colMeans(K_hat <  K),
    over.factors    = colMeans(K_hat >  K),
    K_hat           = K_hat)
}
save(ED.results, T.vec, K.vec, gamma, nsim, file = file.path(out_dir, "Simul_ED.RData"))

# Console summary: share of correctly estimated K
tab <- sapply(ED.results, `[[`, "correct.factors")
rownames(tab) <- T.vec
cat(sprintf("\nShare of correctly estimated K (gamma = %s, %d grid points, %d simulations):\n",
            format(gamma), n_grid, nsim))
print(round(tab, 3))

## ---------------------------------------------------------------------------
## 9. Figure (base graphics in the style of the flm/fed plot methods)
## ---------------------------------------------------------------------------
plot_ed_simulation <- function(ED.results, T.vec) {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  par(mfrow = c(1, length(ED.results)), mar = c(5, 4, 4, 1))
  
  for (k in seq_along(ED.results)) {
    res <- ED.results[[k]]
    K <- as.numeric(sub("K=", "", names(ED.results)[k]))
    
    plot(T.vec, res$correct.factors, type = "n", ylim = c(0, 1),
         xlab = "T", ylab = if (k == 1) "Share of correctly estimated K" else "",
         main = bquote(K == .(K)))
    abline(h = c(0, 1), lty = 2, col = "gray")
    lines(T.vec, res$correct.factors, lty = 1, lwd = 2, col = "darkblue")
    points(T.vec, res$correct.factors, pch = 16, col = "darkblue")
  }
  invisible()
}

pdf(file.path(out_dir, "ED_Simul_Performance.pdf"), width = 9, height = 3.6)
plot_ed_simulation(ED.results, T.vec)
invisible(dev.off())
if (interactive()) plot_ed_simulation(ED.results, T.vec)
cat("\nFigure written to", file.path(out_dir, "ED_Simul_Performance.pdf"), "\n")
