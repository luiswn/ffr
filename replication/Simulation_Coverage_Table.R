###############################################################################
#  Replication code: Table "Bias and pointwise coverage rate of 95% confidence
#  intervals"
#
#  DGP 1 (homoskedastic u) and DGP 2 (heteroskedastic u, sd = sqrt(f_{1t}^2)),
#  T in {50, 100, 500, 1000}, 5000 Monte Carlo repetitions, 200 grid points.
#
#  Output: FFR_sim_results/Simul_<DGP>.RData
#  (coverage_result_om1, bias_result_om1, ..., dimension 200 x 200 x 4),
#  and the filled LaTeX table (printed and written to FFR_sim_results/).
#
#  Base R only (package 'parallel' ships with R).
###############################################################################

## ---------------------------------------------------------------------------
## 0. Settings
## ---------------------------------------------------------------------------
nsimul     <- 5000
K          <- 3
n_grid     <- 200
T.blocks   <- list(c(50, 100), c(500, 1000))
dgps       <- c("homo", "hetero")
chunk_size <- 250        # repetitions per parallel job (any value gives identical results)
n_cores    <- max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)
out_dir    <- "FFR_sim_results"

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

get_Qinv_rows <- function(j, K_values) {
  J <- length(K_values)
  if(j < 1 || j > J) stop(sprintf("j must be between 1 and %d", J))
  start_idx <- 2 + if(j > 1) sum(K_values[1:(j-1)]) else 0
  start_idx:(start_idx + K_values[j] - 1)
}

# Row-replication of a vector: identical to pracma::repmat(v, n, 1)
rep_rows <- function(v, n) matrix(v, n, length(v), byrow = TRUE)

## ---------------------------------------------------------------------------
## 2. True coefficient functions and fixed design objects
## ---------------------------------------------------------------------------
beta1_rs <- rand.biv.beta(Y.grid, X.grid, K, seed = 4568)
beta2_rs <- rand.biv.beta(Y.grid, X.grid, K, seed = 505)
rng_start <- .Random.seed

if (!identical(RNGkind()[1:2], c("Mersenne-Twister", "Inversion")))
  stop("Default RNG kinds (Mersenne-Twister / Inversion) are required for replication.")

full.basis.X <- fourier.basis(X.grid, 3*K)
psi1 <- full.basis.X[, 1:K]
psi2 <- full.basis.X[, 1:K]
t_psi1 <- t(psi1); t_psi2 <- t(psi2)
t_e_basis <- t(full.basis.X[, (K+1):(3*K)])
t_bern    <- t(bernstein.basis(2*K, (2*K+1), Y.grid))
beta1_r <- matrix(NA, Y.gridlength, K)
beta2_r <- matrix(NA, Y.gridlength, K)
for (l in 1:K) {
  beta1_r[,l] <- rowMeans(beta1_rs * rep_rows(as.matrix(psi1)[,l], Y.gridlength))
  beta2_r[,l] <- rowMeans(beta2_rs * rep_rows(as.matrix(psi2)[,l], Y.gridlength))
}
t_beta1_r <- t(beta1_r); t_beta2_r <- t(beta2_r)

# Number of U(0,1) draws one repetition consumes for a T-block:
# 8*K*T normals per T (factors 2KT, X errors 4KT, u 2KT), 2 uniforms per normal.
unif_per_rep <- function(T.block) 2 * 8 * K * sum(T.block)

## ---------------------------------------------------------------------------
## 3. Pointwise Bartlett long-run variances
##
##    Alternative code computes, for every (r,s),
##       Gamma_0 + sum_{h=1}^{L} 2 (1 - h/(L+1)) Gamma_h,
##       Gamma_h = T^{-1} sum_{t=h+1}^{T} xi_t xi_{t-h}.
##    Counting how often each product xi_a xi_b appears shows that this equals
##       (T (L+1))^{-1} sum_{t=1}^{T+L} M_t^2,   M_t = sum_{i=0}^{L} xi_{t-i},
##    with xi_t = 0 outside 1..T.
##
##    By the definition of the estimator, xi_t splits into
##       xi_t(r,s) = sum_{a<=K_j} Psi_j(s,a) R[t,a,r]  +  P[t,r] E[t,s],
##    with R[t,a,r] = u_t(r) ([Q^-1]_j z_t)_a - sum_k ([Q^-1]_j A_kt)_a h_kt'B_k(r)
##    (xi1 + xi3), P = h_jt'B_j(r) and E = eps_hat_j(s) (xi2). Expanding M_t^2
##    gives three exact terms, each computed with matrix products:
##       Psi-Psi : sum_t (sum_a Psi(s,a) Ms[t,a,r])^2                 (Ms = moving sums of R)
##       cross   : sum_a Psi(s,a) sum_t P[t,r] Mf[t,a,r] E[t,s]       (Mf = forward sums of Ms)
##       eps-eps : sum_{|h|<=L} (L+1-|h|) sum_t P[t,r]P[t-h,r] E[t,s]E[t-h,s]
##    Nothing is truncated or projected; the r- and s-grids are used in full.
## ---------------------------------------------------------------------------

# Column-wise cumulative sums of a T x N matrix with a leading row of zeros
cumsum0 <- function(M) {
  out <- vapply(seq_len(ncol(M)), function(k) cumsum(c(0, M[, k])), numeric(nrow(M) + 1))
  dim(out) <- c(nrow(M) + 1, ncol(M)); out
}

# Moving sums along the first dimension of an array [T, ...]:
# out[t, ...] = sum_{i=0}^{L} R[t-i, ...] for t = 1..T+L (R = 0 outside 1..T)
moving_sum <- function(R, L) {
  dims <- dim(R); Tn <- dims[1]
  Rm <- R; dim(Rm) <- c(Tn, prod(dims[-1]))
  Cs <- cumsum0(Rm); tt <- seq_len(Tn + L)
  out <- Cs[pmin(tt, Tn) + 1, , drop = FALSE] - Cs[pmax(tt - L - 1, 0) + 1, , drop = FALSE]
  dim(out) <- c(Tn + L, dims[-1]); out
}

# Forward sums of the moving sums: out[t, ...] = sum_{i=0}^{L} Ms[t+i, ...], t = 1..T
forward_sum <- function(Ms, L) {
  dims <- dim(Ms); Tn <- dims[1] - L
  Mm <- Ms; dim(Mm) <- c(dims[1], prod(dims[-1]))
  Cs <- cumsum0(Mm); tt <- seq_len(Tn)
  out <- Cs[tt + L + 1, , drop = FALSE] - Cs[tt, , drop = FALSE]
  dim(out) <- c(Tn, dims[-1]); out
}

# sum_t (sum_c S[s,c] Ms[t,c,r])^2 for all (r,s); Ms: [T', p, n_r], S: n_s x p
psi_quad <- function(Ms, S) {
  p <- dim(Ms)[2]; nr <- dim(Ms)[3]
  G  <- vapply(seq_len(nr), function(r) as.vector(crossprod(Ms[, , r])), numeric(p * p))
  SS <- S[, rep(seq_len(p), times = p), drop = FALSE] *
        S[, rep(seq_len(p), each  = p), drop = FALSE]
  crossprod(G, t(SS))
}

# Variance when xi_t(r,s) = sum_a S[s,a] R[t,a,r] only (used for W and V)
lrv_diag <- function(R, S, L) {
  Tn <- dim(R)[1]
  psi_quad(moving_sum(R, L), S) / (Tn * (L + 1))
}

# Full FFR variance Omega_j(r,r,s,s): Psi part R, correction part P (T x n_r) and E (T x n_s)
omega_diag <- function(R, Psi, P, E, L) {
  Tn <- dim(R)[1]; Kj <- dim(R)[2]; nr <- dim(R)[3]
  Ms <- moving_sum(R, L)
  Mf <- forward_sum(Ms, L)
  term_pp <- psi_quad(Ms, Psi)
  term_cross <- matrix(0, nr, ncol(E))
  for (a in seq_len(Kj))
    term_cross <- term_cross + crossprod(P * Mf[, a, ], E) * rep(Psi[, a], each = nr)
  lagged <- function(M, h) M[(h + 1):Tn, , drop = FALSE] * M[1:(Tn - h), , drop = FALSE]
  kern <- c(L + 1, 2 * (L + 1 - seq_len(L)))          # weights for h = 0 and +-h
  P_st <- do.call(rbind, lapply(0:L, function(h) kern[h + 1] * lagged(P, h)))
  E_st <- do.call(rbind, lapply(0:L, function(h) lagged(E, h)))
  term_ee <- crossprod(P_st, E_st)
  (term_ee + 2 * term_cross + term_pp) / (Tn * (L + 1))
}

## ---------------------------------------------------------------------------
## 4. One repetition for one T
## ---------------------------------------------------------------------------
simulate_once <- function(Tn, dgp) {
  K_vec <- c(K, K); J <- length(K_vec)
  n_r <- Y.gridlength; n_s <- X.gridlength

  # ---- DGP (identical order of random draws) ----
  factor.draws1 <- matrix(rnorm(n = Tn*K, 0, 1), Tn, K)
  factor.draws2 <- matrix(rnorm(n = Tn*K, 0, 1), Tn, K)
  z <- cbind(rep(1, nrow(factor.draws1)), factor.draws1, factor.draws2)
  Psi <- list(psi1, psi2)

  CC.func1 <- factor.draws1 %*% t_psi1
  CC.func2 <- factor.draws2 %*% t_psi2
  e.draws1 <- matrix(rnorm(n = Tn*2*K, 0, 0.5), Tn, 2*K)
  e.draws2 <- matrix(rnorm(n = Tn*2*K, 0, 0.5), Tn, 2*K)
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
  alpha <- rep(0, n_r)
  Y <- alpha + pred.component1 + pred.component2 + u.func

  # ---- Estimation ----
  Y_bar <- colMeans(Y); X1_bar <- colMeans(X1); X2_bar <- colMeans(X2)
  Yc  <- Y  - rep_rows(Y_bar,  Tn)
  X1c <- X1 - rep_rows(X1_bar, Tn)
  X2c <- X2 - rep_rows(X2_bar, Tn)

  C1_hat <- t(X1c) %*% Yc / Tn
  D1_hat <- C1_hat %*% t(C1_hat) / n_r
  eigendecomp <- eigen(D1_hat)
  psi1_hat <- as.matrix(eigendecomp$vectors[, 1:K])
  lambda1_hat <- eigendecomp$values[1:K]
  norm <- sqrt(colMeans(psi1_hat^2))
  psi1_hat <- psi1_hat / matrix(rep(norm, each=nrow(psi1_hat)), nrow(psi1_hat), ncol(psi1_hat))
  lambda1_hat <- lambda1_hat * norm^2

  C2_hat <- t(X2c) %*% Yc / Tn
  D2_hat <- C2_hat %*% t(C2_hat) / n_r
  eigendecomp <- eigen(D2_hat)
  psi2_hat <- as.matrix(eigendecomp$vectors[, 1:K])
  lambda2_hat <- eigendecomp$values[1:K]
  norm <- sqrt(colMeans(psi2_hat^2))
  psi2_hat <- psi2_hat / matrix(rep(norm, each=nrow(psi2_hat)), nrow(psi2_hat), ncol(psi2_hat))
  lambda2_hat <- lambda2_hat * norm^2

  Psi_hat <- list(psi1_hat, psi2_hat)
  Lambda_hat <- list(lambda1_hat, lambda2_hat)

  f1_hat <- X1c %*% psi1_hat / n_s
  f2_hat <- X2c %*% psi2_hat / n_s
  z_hat <- cbind(rep(1, nrow(f1_hat)), f1_hat, f2_hat)
  F_hat <- list(f1_hat, f2_hat)

  B_hat <- solve(t(z_hat) %*% z_hat) %*% t(z_hat) %*% Y
  beta1_rs_hat <- t(B_hat[get_Qinv_rows(1, K_vec),]) %*% t(psi1_hat)
  beta2_rs_hat <- t(B_hat[get_Qinv_rows(2, K_vec),]) %*% t(psi2_hat)
  Y_hat <- z_hat %*% B_hat
  u_hat <- Y - Y_hat

  epsilon1_hat <- X1c - f1_hat %*% t(psi1_hat)
  epsilon2_hat <- X2c - f2_hat %*% t(psi2_hat)
  Epsilon_hat <- list(epsilon1_hat, epsilon2_hat)

  B_tilde <- solve(t(z) %*% z) %*% t(z) %*% Y
  beta1_rs_tilde <- t(B_tilde[get_Qinv_rows(1, K_vec),]) %*% t(psi1)
  beta2_rs_tilde <- t(B_tilde[get_Qinv_rows(2, K_vec),]) %*% t(psi2)
  Y_tilde <- z %*% B_tilde
  u_tilde <- Y - Y_tilde

  # ---- Variance estimation: Omega (FFR) and W (uncorrected) ----
  Q_hat = t(z_hat) %*% z_hat / Tn
  Q_hat_inv = solve(Q_hat)
  L_T <- floor(log(Tn))                                          # Bartlett truncation lag

  HB <- list(); A <- list()
  for (k in 1:J) {
    rows_k  <- get_Qinv_rows(k, K_vec)
    gamma_k <- t(F_hat[[k]]) %*% Yc / Tn
    y_k     <- Yc %*% t(gamma_k) / n_r
    H_k     <- sweep(y_k, 2, Lambda_hat[[k]], "/")
    HB[[k]] <- H_k %*% B_hat[rows_k, , drop = FALSE]                 # T x n_r
    m_k     <- t(z_hat) %*% Epsilon_hat[[k]] / Tn
    A[[k]]  <- Epsilon_hat[[k]] %*% t(m_k) / n_s                     # T x M
  }

  Omega <- vector("list", J); W <- vector("list", J)
  for (j in 1:J) {
    Kj <- K_vec[j]
    Q_hat_inv_sub <- Q_hat_inv[get_Qinv_rows(j, K_vec), , drop = FALSE]
    Qz <- z_hat %*% t(Q_hat_inv_sub)                                  # row t: ([Q^-1]_j z_t)'
    QA <- lapply(1:J, function(k) A[[k]] %*% t(Q_hat_inv_sub))       # row t: ([Q^-1]_j A_kt)'
    # xi1_t + xi3_t = sum_a Psi_j(s,a) R[t,a,r];  xi1_t alone gives W
    R  <- array(0, dim = c(Tn, Kj, n_r))
    Rw <- array(0, dim = c(Tn, Kj, n_r))
    for (a in 1:Kj) {
      xi1_a <- u_hat * Qz[, a]
      Rw[, a, ] <- xi1_a
      xi3_a <- QA[[1]][, a] * HB[[1]]
      for (k in seq_len(J)[-1]) xi3_a <- xi3_a + QA[[k]][, a] * HB[[k]]
      R[, a, ] <- xi1_a - xi3_a
    }
    # xi2_t = eps_jt(s) h_jt'B_j(r) enters through HB[[j]] and Epsilon_hat[[j]]
    Omega[[j]] <- omega_diag(R, Psi_hat[[j]], HB[[j]], Epsilon_hat[[j]], L_T)
    W[[j]]     <- lrv_diag(Rw, Psi_hat[[j]], L_T)
  }

  # ---- V: HC estimator with known factors and loadings ----
  Q_tilde = t(z) %*% z / Tn
  Q_tilde_inv = solve(Q_tilde)
  V <- vector("list", J)
  for (j in 1:J) {
    Q_tilde_inv_sub <- Q_tilde_inv[get_Qinv_rows(j, K_vec), , drop = FALSE]
    Qz <- z %*% t(Q_tilde_inv_sub)
    Rv <- array(0, dim = c(Tn, K_vec[j], n_r))
    for (a in 1:K_vec[j]) Rv[, a, ] <- u_tilde * Qz[, a]
    V[[j]] <- lrv_diag(Rv, Psi[[j]], L_T)
  }

  list(b1_hat = beta1_rs_hat, b2_hat = beta2_rs_hat,
       b1_tilde = beta1_rs_tilde, b2_tilde = beta2_rs_tilde,
       Om1 = Omega[[1]], Om2 = Omega[[2]], W1 = W[[1]], W2 = W[[2]],
       V1 = V[[1]], V2 = V[[2]])
}

# Coverage indicator exactly as in the original (NA counts as not covered)
covered <- function(truth, est, var, Tn) {
  low  <- est - qnorm(0.975) * sqrt(var / Tn)
  high <- est + qnorm(0.975) * sqrt(var / Tn)
  x <- truth >= low & truth <= high
  x[is.na(x)] <- FALSE
  x
}

## ---------------------------------------------------------------------------
## 5. One job = repetitions s_from..s_to of one (DGP, T-block)
##    Returns sums over repetitions (counts / summed biases).
## ---------------------------------------------------------------------------
run_job <- function(job) {
  T.block <- job$T.block; nT <- length(T.block)
  file <- file.path(out_dir, sprintf("job_%s_T%s_s%05d-%05d.rds", job$dgp,
                                     paste(T.block, collapse = "-"), job$s_from, job$s_to))
  if (file.exists(file)) return(readRDS(file))

  # Start from the RNG state of the original runs and skip earlier repetitions
  assign(".Random.seed", rng_start, envir = globalenv())
  n_skip <- unif_per_rep(T.block) * (job$s_from - 1)
  while (n_skip > 0) { m <- min(n_skip, 1e7); invisible(runif(m)); n_skip <- n_skip - m }

  dims <- c(Y.gridlength, X.gridlength, nT)
  acc <- list()
  for (nm in c("coverage_result_om1", "bias_result_om1", "coverage_result_om2",
               "bias_result_om2", "coverage_result_w1", "coverage_result_w2",
               "coverage_result_v1", "bias_result_v1", "coverage_result_v2",
               "bias_result_v2")) acc[[nm]] <- array(0, dim = dims)

  for (s in job$s_from:job$s_to) {
    if (s == job$s_from) seed_before <- get(".Random.seed", envir = globalenv())
    for (i in seq_len(nT)) {
      Tn <- T.block[i]
      o <- tryCatch(simulate_once(Tn, job$dgp), error = function(e)
        stop(sprintf("DGP '%s', T = %d, repetition %d: %s", job$dgp, Tn, s,
                     conditionMessage(e)), call. = FALSE))
      if (!all(vapply(o, function(x) all(is.finite(x)), logical(1))))
        stop(sprintf("DGP '%s', T = %d, repetition %d: non-finite estimates or variances",
                     job$dgp, Tn, s), call. = FALSE)
      acc$coverage_result_om1[,,i] <- acc$coverage_result_om1[,,i] + covered(beta1_rs, o$b1_hat,   o$Om1, Tn)
      acc$coverage_result_om2[,,i] <- acc$coverage_result_om2[,,i] + covered(beta2_rs, o$b2_hat,   o$Om2, Tn)
      acc$coverage_result_w1[,,i]  <- acc$coverage_result_w1[,,i]  + covered(beta1_rs, o$b1_hat,   o$W1,  Tn)
      acc$coverage_result_w2[,,i]  <- acc$coverage_result_w2[,,i]  + covered(beta2_rs, o$b2_hat,   o$W2,  Tn)
      acc$coverage_result_v1[,,i]  <- acc$coverage_result_v1[,,i]  + covered(beta1_rs, o$b1_tilde, o$V1,  Tn)
      acc$coverage_result_v2[,,i]  <- acc$coverage_result_v2[,,i]  + covered(beta2_rs, o$b2_tilde, o$V2,  Tn)
      acc$bias_result_om1[,,i] <- acc$bias_result_om1[,,i] + (o$b1_hat   - beta1_rs)
      acc$bias_result_om2[,,i] <- acc$bias_result_om2[,,i] + (o$b2_hat   - beta2_rs)
      acc$bias_result_v1[,,i]  <- acc$bias_result_v1[,,i]  + (o$b1_tilde - beta1_rs)
      acc$bias_result_v2[,,i]  <- acc$bias_result_v2[,,i]  + (o$b2_tilde - beta2_rs)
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
    "K", "Y.gridlength", "X.gridlength", "out_dir", "beta1_rs", "beta2_rs", "rng_start",
    "psi1", "psi2", "t_psi1", "t_psi2", "t_e_basis", "t_bern", "t_beta1_r", "t_beta2_r",
    "get_Qinv_rows", "rep_rows", "unif_per_rep", "cumsum0", "moving_sum", "forward_sum",
    "psi_quad", "lrv_diag", "omega_diag",
    "simulate_once", "covered", "run_job", "safe_run_job"))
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
## 7. Combine: dimension 200 x 200 x length(T.vec)
## ---------------------------------------------------------------------------
final <- list()
for (dgp in dgps) {
  out <- list()
  for (b in seq_along(T.blocks)) {
    sel <- Filter(function(r) r$dgp == dgp && identical(r$T.block, T.blocks[[b]]), results)
    stopifnot(sum(sapply(sel, `[[`, "n")) == nsimul)
    iT <- match(T.blocks[[b]], T.vec)
    for (nm in names(sel[[1]]$acc)) {
      if (is.null(out[[nm]])) out[[nm]] <- array(0, dim = c(Y.gridlength, X.gridlength, length(T.vec)))
      out[[nm]][,,iT] <- Reduce(`+`, lapply(sel, function(r) r$acc[[nm]])) / nsimul
    }
  }
  final[[dgp]] <- out
  with(out, save(coverage_result_om1, bias_result_om1, coverage_result_om2, bias_result_om2,
                 coverage_result_w1, coverage_result_w2, coverage_result_v1, bias_result_v1,
                 coverage_result_v2, bias_result_v2, T.vec,
                 file = file.path(out_dir, sprintf("Simul_%s.RData", dgp))))
}

## ---------------------------------------------------------------------------
## 8. LaTeX table (beta_1: grid averages of the pointwise bias and coverage)
## ---------------------------------------------------------------------------
fmt <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.3f", x))
row_tex <- function(label, nm, f = mean) {
  v <- unlist(lapply(dgps, function(dgp)
    sapply(seq_along(T.vec), function(i) f(final[[dgp]][[nm]][,,i]))))
  paste0("\t\t", label, " & ", paste(fmt(v), collapse = " & "), " \\\\")
}
abs_mean <- function(x) mean(abs(x))

tex <- c(
  "\\begin{table}[!t]\\centering",
  "\t\\caption{Average absolute bias and pointwise coverage rate of 95\\% confidence intervals for $\\beta_1(r,s)$.}",
  "\t\\begin{tabular}{@{}lcccc|cccc@{}}",
  "\t\t\\toprule",
  "\t\t& \\multicolumn{4}{c}{DGP 1: Homoskedastic} & \\multicolumn{4}{c}{DGP 2: Heteroskedastic} \\\\",
  "\t\t\\cmidrule(r){2-5} \\cmidrule(l){6-9}",
  paste0("\t\t$T$ & ", paste(rep(T.vec, 2), collapse = " & "), " \\\\"),
  "\t\t\\midrule",
  "\t\t\\multicolumn{9}{@{}l@{}}{\\textit{Bias}} \\\\",
  row_tex("Known factors", "bias_result_v1",  abs_mean),
  row_tex("FFR",         "bias_result_om1", abs_mean),
  "\t\t\\midrule",
  "\t\t\\multicolumn{9}{@{}l@{}}{\\textit{Coverage rate}} \\\\",
  row_tex("Known factors", "coverage_result_v1"),
  row_tex("Uncorrected", "coverage_result_w1"),
  row_tex("FFR",         "coverage_result_om1"),
  "\t\t\\bottomrule",
  "\t\\end{tabular}",
  "\t\\label{table:simu.estimator}",
  "\\end{table}")
writeLines(tex, file.path(out_dir, "table_simu_estimator.tex"))
cat("\n", tex, sep = "\n")
