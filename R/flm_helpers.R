## ===========================================================================
## Internal helpers: pointwise Bartlett long-run variances
## ===========================================================================
##
## For a process xi_t(r,s), t = 1, ..., T, the Bartlett estimator on the
## diagonal is
##
##   Omega(r,s) = Gamma_0 + sum_{h=1}^{L} 2 (1 - h/(L+1)) Gamma_h,
##   Gamma_h    = T^{-1} sum_{t=h+1}^{T} xi_t(r,s) xi_{t-h}(r,s).
##
## Counting how often each product xi_a xi_b appears gives the exact identity
##
##   Omega(r,s) = (T (L+1))^{-1} sum_{t=1}^{T+L} M_t(r,s)^2,
##   M_t        = sum_{i=0}^{L} xi_{t-i},   with xi_t = 0 outside 1..T,
##
## so the estimator only needs moving sums of xi_t. In the functional factor
## regression the influence function has the structure
##
##   xi_t(r,s) = sum_a Psi(s,a) R[t,a,r] + P[t,r] E[t,s],
##
## and expanding M_t^2 gives three exact terms, each a matrix product:
##
##   Psi-Psi : sum_t ( sum_a Psi(s,a) Ms[t,a,r] )^2              Ms = moving sums of R
##   cross   : sum_a Psi(s,a) sum_t P[t,r] Mf[t,a,r] E[t,s]      Mf = forward sums of Ms
##   eps-eps : sum_{|h|<=L} (L+1-|h|) sum_t P[t,r] P[t-h,r] E[t,s] E[t-h,s]
##
## Nothing is truncated or projected: the result equals the direct
## lag-by-lag computation up to floating-point error, but never forms
## xi_t(r,s) as a T x n_r x n_s array.
## ===========================================================================

#' Column-wise cumulative sums with a leading row of zeros
#'
#' @param M A T x N matrix.
#' @return A (T+1) x N matrix whose row t+1 holds the sum of rows 1..t of M.
#' @noRd
cumsum0 <- function(M) {
  out <- vapply(seq_len(ncol(M)),
                function(k) cumsum(c(0, M[, k])),
                numeric(nrow(M) + 1))
  dim(out) <- c(nrow(M) + 1, ncol(M))
  out
}

#' Backward moving sums along the time dimension
#'
#' out[t, ...] = sum_{i=0}^{L} X[t-i, ...] for t = 1, ..., T+L,
#' with X = 0 outside 1..T.
#'
#' @param X An array whose first dimension is time (length T).
#' @param L Non-negative integer, the Bartlett truncation lag.
#' @return An array with first dimension T+L and the remaining dimensions of X.
#' @noRd
moving_sum <- function(X, L) {
  dims <- dim(X)
  Tn <- dims[1]
  X_mat <- X
  dim(X_mat) <- c(Tn, prod(dims[-1]))

  Cs <- cumsum0(X_mat)
  tt <- seq_len(Tn + L)
  out <- Cs[pmin(tt, Tn) + 1, , drop = FALSE] - Cs[pmax(tt - L - 1, 0) + 1, , drop = FALSE]

  dim(out) <- c(Tn + L, dims[-1])
  out
}

#' Forward sums of the moving sums
#'
#' out[t, ...] = sum_{i=0}^{L} Ms[t+i, ...] for t = 1, ..., T.
#'
#' @param Ms Output of moving_sum(), first dimension T+L.
#' @param L Non-negative integer, the Bartlett truncation lag.
#' @return An array with first dimension T and the remaining dimensions of Ms.
#' @noRd
forward_sum <- function(Ms, L) {
  dims <- dim(Ms)
  Tn <- dims[1] - L
  Ms_mat <- Ms
  dim(Ms_mat) <- c(dims[1], prod(dims[-1]))

  Cs <- cumsum0(Ms_mat)
  tt <- seq_len(Tn)
  out <- Cs[tt + L + 1, , drop = FALSE] - Cs[tt, , drop = FALSE]

  dim(out) <- c(Tn, dims[-1])
  out
}

#' Quadratic form sum_t ( sum_a S[s,a] Ms[t,a,r] )^2 for all (r,s)
#'
#' Written as sum_{a,b} S[s,a] S[s,b] G[a,b,r] with G[,,r] = Ms[,,r]' Ms[,,r],
#' which is a single matrix product.
#'
#' @param Ms Array [T', p, n_r].
#' @param S Matrix n_s x p (the loadings Psi_j).
#' @return Matrix n_r x n_s.
#' @noRd
psi_quad <- function(Ms, S) {
  p <- dim(Ms)[2]
  n_r <- dim(Ms)[3]

  # Column r of G holds vec(Ms[,,r]' Ms[,,r]), a p^2-vector
  G <- vapply(seq_len(n_r),
              function(r) as.vector(crossprod(matrix(Ms[, , r], ncol = p))),
              numeric(p * p))
  G <- matrix(G, nrow = p * p)

  # Row s of SS holds vec(S[s,] S[s,]'), in the same ordering as vec() above
  SS <- S[, rep(seq_len(p), times = p), drop = FALSE] *
    S[, rep(seq_len(p), each = p), drop = FALSE]

  crossprod(G, t(SS))
}

#' Lagged elementwise product M[t, ] * M[t-h, ] for t = h+1, ..., T
#' @noRd
lagged_product <- function(M, h) {
  Tn <- nrow(M)
  M[(h + 1):Tn, , drop = FALSE] * M[1:(Tn - h), , drop = FALSE]
}

#' Pointwise Bartlett long-run variance of a functional influence function
#'
#' Computes the diagonal Omega(r,s) of the Bartlett HAC estimator for
#'   xi_t(r,s) = sum_a Psi(s,a) R[t,a,r] + P[t,r] E[t,s].
#' If P and E are NULL, only the first part is used (e.g. for the
#' least-squares part alone).
#'
#' @param R Array [T, K_j, n_r].
#' @param Psi Matrix n_s x K_j.
#' @param P Matrix T x n_r, or NULL.
#' @param E Matrix T x n_s, or NULL.
#' @param L Non-negative integer, the Bartlett truncation lag (L < T).
#' @return Matrix n_r x n_s with Omega(r,s).
#' @noRd
bartlett_lrv_diag <- function(R, Psi, P = NULL, E = NULL, L) {
  Tn  <- dim(R)[1]
  K_j <- dim(R)[2]
  n_r <- dim(R)[3]

  # Psi-Psi term
  Ms <- moving_sum(R, L)
  out <- psi_quad(Ms, Psi)

  if (!is.null(P) && !is.null(E)) {
    # Cross term
    Mf <- forward_sum(Ms, L)
    term_cross <- matrix(0, n_r, ncol(E))
    for (a in seq_len(K_j)) {
      PM_a <- P * matrix(Mf[, a, ], nrow = Tn)                 # T x n_r
      term_cross <- term_cross + sweep(crossprod(PM_a, E), 2, Psi[, a], "*")
    }

    # eps-eps term: Bartlett-weighted lagged products, weights (L+1) at h = 0
    # and 2 (L+1-h) for h = 1..L (covering both +h and -h)
    term_ee <- matrix(0, n_r, ncol(E))
    for (h in 0:L) {
      w_h <- if (h == 0) L + 1 else 2 * (L + 1 - h)
      term_ee <- term_ee + w_h * crossprod(lagged_product(P, h), lagged_product(E, h))
    }

    out <- out + 2 * term_cross + term_ee
  }

  out / (Tn * (L + 1))
}

#' Unpack functional variables supplied as list(type = "functional", data = ...)
#'
#' @param data A list of variables as accepted by flm().
#' @return The same list, with every such variable replaced by its data matrix.
#' @noRd
unwrap_functional <- function(data) {
  data[] <- lapply(data, function(x) {
    if (is.list(x) && identical(x$type, "functional")) x$data else x
  })
  data
}

#' Eigendecomposition of D_hat = C_hat C_hat' / n_Y used by the factor estimator
#'
#' Shared by flm() and tune.fed() so that cached decompositions are
#' bit-for-bit identical to the ones flm() would compute itself.
#'
#' @param X_mat T x p matrix of a functional regressor.
#' @param Y T x n_Y matrix of the functional response.
#' @return The output of eigen(D_hat).
#' @noRd
ed_decomp <- function(X_mat, Y) {
  T <- nrow(X_mat)
  X_bar <- colMeans(X_mat)
  Y_bar <- colMeans(Y)
  C_hat <- t(X_mat - pracma::repmat(X_bar, T, 1)) %*%
    (Y - pracma::repmat(Y_bar, T, 1)) / T
  D_hat <- C_hat %*% t(C_hat) / ncol(Y)
  eigen(D_hat)
}
