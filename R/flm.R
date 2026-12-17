#' Fitting fully functional linear models
#'
#' @description
#' Fits a linear model with functional response and functional/scalar predictors.
#' This implementation is based on the functional factor regression approach which enables statistical
#' inference in function-on-function linear regressions.
#'
#' @param formula an object of class \code{\link[stats]{formula}} which is a symbolic description of the model to be fitted.
#'        A model takes the form \code{response ~ regressors}, where \code{response} is the functional response matrix and \code{regressors}
#'        are a series of functional and/or scalar response matrices/vectors. A "regressors" specification of the form
#'        \code{regressor1 + regressor2} indicates a regression on both variables. A formula specification \code{response ~ .} implies
#'        a regression on all other variables in \code{data} besides \code{response}.
#' @param data an object of class \code{list} which contains the variables in the model. Each named object within the list is considered
#'        either a functional or a scalar variable. Functional variables are matrices with the number of sample observations T equal the
#'        number of rows and the number of functional observations on an equidistant grid equal the number of columns. Scalar variables
#'        are vectors of length equal to the number of sample observations T, or matrices of column length 1. Additionally, one
#'        can define the \code{type} of each object within the list as either \code{functional} or \code{scalar} for improved reproducibility,
#'        i.e. \code{list(type = "functional", data = X)} or \code{list(type = "scalar", data = w)}. While
#'        the number of sample observations must be the same for all objects, the number of functional observations might differ from
#'        functional variable to functional variable.
#' @param K a vector of positive integers specifying the number of factors for each functional regressor.
#'        Must be the same length as the number of functional predictors in the model.
#'        Names should match the functional predictor names in \code{data}. For anonymous vectors,
#'        the values are matched according to the order of regressors in the \code{formula}.
#'        See \code{\link{fed}} and \code{\link{tune.fed}} for consistent estimation of the number of factors.
#' @param conf.level confidence level (usually between 0.9 and 0.999) used for calculating the confidence regions for
#'        all bivariate function coefficients. Default is 0.95 (95% confidence).
#' @param inference logical. If \code{FALSE}, only the point estimates of all regression objects are computed which speeds up the runtime
#'        significantly. This might be useful in combination with \code{\link{predict.flm}} for large forecasting loops. Default is \code{TRUE}. Note that
#'        \code{inference = FALSE} leads to limited functionality of \code{\link{plot.summary.flm}}.
#' @param hac.lag truncation lag of the Bartlett kernel used in the heteroskedasticity and autocorrelation consistent (HAC)
#'        covariance estimator. Either \code{NULL} (default), in which case \code{floor(log(T))} is used with T being the number of
#'        sample observations, or a single non-negative integer. A value of 0 accounts for heteroskedasticity only. Values larger
#'        than T - 1 are set to T - 1. Only relevant if \code{inference = TRUE}.
#' @param ... currently not used.
#' @param .ed_cache for internal use by \code{\link{tune.fed}} only: an optional named list of precomputed eigendecompositions,
#'        one per functional regressor. Should be left at its default \code{NULL}.
#'
#' @details
#' The function implements the functional factor regression approach for statistical inference in function-on-function linear models,
#' introduced by Otto & Winter (2025). It handles both functional and scalar predictors and provides confidence regions when \code{inference = TRUE}.
#' Consult the original paper for details about the method.
#'
#' Inference is based on the pointwise asymptotic normality of the estimated coefficient surfaces. The asymptotic covariance
#' function takes the estimation error of the factors and loadings into account and is estimated by a HAC estimator with
#' Bartlett weights \eqn{1 - h/(L + 1)} for the lags \eqn{h = 1, \ldots, L}, where \eqn{L} is set by \code{hac.lag}. The reported z-statistics are
#' asymptotically standard normal under the null hypothesis that the coefficient surface is zero at the respective grid point.
#' Confidence regions are pointwise and use standard normal quantiles.
#'
#' Formula specification examples:
#' \itemize{
#'   \item \code{Y ~ X} - Simple functional regression with one functional predictor
#'   \item \code{Y ~ X1 + X2} - Multiple functional predictors
#'   \item \code{Y ~ X + w} - Mixed functional and scalar predictors
#'   \item \code{Y ~ .} - Use all variables in \code{data} except the response
#' }
#'
#' @return An object of class "flm" containing:
#'   \item{info}{List with the matched call, number of observations, and grid information about the data:
#'     \itemize{
#'       \item{call}{The matched function call}
#'       \item{n_obs}{Number of observations}
#'       \item{grid_info}{Grid information for the response and predictors}
#'     }
#'   }
#'   \item{coefficients}{List with four components:
#'     \itemize{
#'       \item{beta}{Functional coefficient surfaces for each predictor}
#'       \item{intercept}{Functional intercept coefficient}
#'       \item{scalar}{Univariate functional coefficients for the scalar predictors}
#'       \item{B}{Matrix of coefficients from finite regression representation}
#'     }
#'   }
#'   \item{residuals}{List containing:
#'     \itemize{
#'       \item{Y}{The regression residuals}
#'       \item{X}{The regressors' factor model equation errors}
#'     }
#'   }
#'   \item{fitted}{List containing:
#'     \itemize{
#'       \item{Y}{The fitted values of the response}
#'       \item{factors}{Information about the fitted factor models for the regressors}
#'     }
#'   }
#'   \item{inference}{When \code{inference=TRUE}, a list containing:
#'     \itemize{
#'       \item{covariance}{Pointwise asymptotic (HAC) variances of the coefficient surfaces}
#'       \item{z_values}{z-statistics for coefficient surfaces}
#'       \item{conf_bands}{Confidence regions for coefficient surfaces}
#'       \item{conf_level}{The specified confidence level}
#'       \item{hac_lag}{The Bartlett truncation lag used in the covariance estimation}
#'     }
#'   }
#'
#' @section Methods:
#' The following methods are available for "flm" objects:
#' \itemize{
#'   \item \code{\link{print.flm}} for basic model output
#'   \item \code{\link{summary.flm}} for detailed model summaries
#'   \item \code{\link{plot.summary.flm}} for visualizing model components
#'   \item \code{\link{predict.flm}} for generating predictions
#' }
#'
#' @examples
#' \dontrun{
#' # Simulate functional data
#'
#' # Define a Fourier basis function
#' fourier.basis <- function(evalgrid, nbasis) {
#'   basis <- matrix(NA, length(evalgrid), nbasis)
#'   for (k in 1:nbasis) {
#'     if (k == 1) {
#'       basis[, k] <- rep(1, length(evalgrid))
#'     } else {
#'       if (k %% 2 == 0) {
#'         basis[, k] <- sqrt(2) * sin(2 * (k / 2) * pi * evalgrid)
#'       } else {
#'         basis[, k] <- sqrt(2) * cos(2 * floor(k / 2) * pi * evalgrid)
#'       }
#'     }
#'   }
#'   return(basis)
#' }
#'
#' # Function to generate random bivariate beta coefficients
#' rand.biv.beta <- function(Y.grid, X.grid, K, sv = rep(1, K), seed){
#'   if (length(sv) != K || any(sv <= 0)) stop("'sv' must hold K positive singular values")
#'   Y.basis <- fourier.basis(Y.grid, K)
#'   X.basis <- fourier.basis(X.grid, K)
#'   set.seed(seed)
#'   A   <- matrix(rnorm(K * K), K, K)                  # random orthogonal rotations
#'   svd_A <- svd(A)
#'   A_K <- svd_A$u %*% diag(sv, K) %*% t(svd_A$v)      # singular values = sv exactly
#'   Y.basis %*% A_K %*% t(X.basis)
#' }
#'
#' # Set up simulation parameters
#' Y.gridlength <- 200
#' X.gridlength <- 200
#' Y.range <- c(0, ((Y.gridlength - 1) / Y.gridlength))
#' X.range <- c(0, ((X.gridlength - 1) / X.gridlength))
#' Y.grid <- seq(Y.range[1], Y.range[2], length.out = Y.gridlength)
#' X.grid <- seq(X.range[1], X.range[2], length.out = X.gridlength)
#'
#' K <- 3
#' T <- 100 # Number of observations
#'
#' # Generate data
#' four.basis <- fourier.basis(X.grid, 3 * K)
#'
#' f <- matrix(rnorm(n = T * K, 0, 1), T, K)
#' z <- cbind(rep(1, nrow(f)), f)
#' psi <- four.basis[, 1:K]
#' pred.func <- f %*% t(psi)
#' eps <- matrix(rnorm(n = T * 2 * K, 0, 1), T, 2 * K)
#' eps.func <- eps %*% t(four.basis[, (K + 1):(3 * K)])
#'
#' # Create functional predictor
#' X <- pred.func + eps.func
#'
#' # Generate coefficient surface
#' beta <- rand.biv.beta(Y.grid, X.grid, K, seed = 1)
#'
#' # Create scalar predictor
#' w <- as.matrix(rnorm(n = T, 0, 1))
#' alpha <- cos(Y.grid)
#'
#' intercept <- rep(3, Y.gridlength)
#'
#' # Generate error term
#' u <- matrix(rnorm(n = T * 2 * K, 0, 1), T, 2 * K)
#' u.func <- u %*% t(fourier.basis(Y.grid, 2 * K))
#'
#' # Generate response
#' Y <- intercept + (w %*% t(alpha)) + (X %*% t(beta) / X.gridlength) + u.func
#'
#' # Fit functional factor regression model
#' data <- list(Y = Y, X = X, w = list(type = "scalar", data = w))
#' ffr_model <- flm(Y ~ X + w, data = data, K = c(3), conf.level = 0.99, inference = TRUE)
#'
#' # Examine model results
#' summary(ffr_model)
#' plot(summary(ffr_model), predictor = "X", which = "beta")
#'
#' # Make predictions
#' pred <- predict(ffr_model, newdata = data)
#' }
#'
#' @references
#' Otto, S., & Winter, L. (2025). Functional factor regression with an application to electricity price curve modeling.
#'
#' @seealso
#' \code{\link{summary.flm}} for model summaries
#' \code{\link{plot.summary.flm}} for summary plots
#' \code{\link{predict.flm}} for prediction
#' \code{\link{fed}} and \code{\link{tune.fed}} for factor estimation
#' \code{\link[stats]{formula}} for formula specification details
#'
#' @rdname flm
#' @importFrom pracma repmat
#' @keywords models regression functional inference
#' @export
flm <- function(formula, data, K, conf.level = 0.95, inference = TRUE, hac.lag = NULL, ...,
                .ed_cache = NULL) {
  # Validate basic inputs
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
  }
  if (!is.list(data)) {
    stop("'data' must be a list containing observations")
  }
  data <- unwrap_functional(data)

  # Extract variable names from formula
  vars <- all.vars(formula)
  response_var <- all.vars(formula[[2]]) # Left-hand side

  # Handle dot notation in formula
  if (length(all.vars(formula[[3]])) == 1 && all.vars(formula[[3]]) == ".") {
    # If "." is used, include all variables except the response
    predictor_vars <- setdiff(names(data), response_var)
  } else {
    # Otherwise use the variables specified in the formula
    predictor_vars <- setdiff(vars, response_var)
  }

  # Validate that all variables exist in data
  missing_vars <- setdiff(predictor_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("Variables not found in data: ", paste(missing_vars, collapse = ", "))
  }

  is_scalar <- function(var_data) {
    if (is.list(var_data)) {
      # Check if it's a data list object with explicit type
      if (!is.null(var_data$type)) {
        return(var_data$type == "scalar")
      }
    }
    # Check if it's a data frame with a single column
    if (ncol(as.data.frame(var_data)) == 1) {
      return(TRUE)
    }
    # Default to functional if no type specified and not a single-column list
    return(FALSE)
  }

  # Identify scalar and functional predictors
  scalar_vars <- predictor_vars[sapply(data[predictor_vars], is_scalar)]
  functional_vars <- setdiff(predictor_vars, scalar_vars)

  # Validate K for functional predictors only
  if (missing(K)) {
    stop("'K' must be provided to specify the number of factors for functional regressors")
  }
  if (!is.numeric(K) || any(K <= 0) || any(K %% 1 != 0)) {
    stop("'K' must be a vector of positive integers")
  }
  if (length(K) != length(functional_vars)) {
    stop(sprintf(
      "Length of K (%d) must match number of functional predictors (%d)",
      length(K), length(functional_vars)
    ))
  }

  # Name the K vector if it's not already named
  if (is.null(names(K))) {
    names(K) <- functional_vars
  } else {
    if (!all(sort(names(K)) == sort(functional_vars))) {
      stop("Names of K must match functional predictor variables")
    }
  }

  # Extract response and predictor data
  Y <- if (is_scalar(data[[response_var]])) data[[response_var]]$data else data[[response_var]]

  # Extract and validate functional predictors
  X_functional <- lapply(functional_vars, function(var) {
    if (is_scalar(data[[var]])) data[[var]]$data else data[[var]]
  })
  names(X_functional) <- functional_vars

  # Extract scalar predictors
  X_scalar <- lapply(scalar_vars, function(var) {
    var_data <- data[[var]]
    if (is_scalar(var_data)) {
      # Check if it's a data list object with $data structure
      if (is.list(var_data) && !is.null(var_data$data)) {
        return(var_data$data)
      }
      # Otherwise return the data directly
      return(var_data)
    }
    return(var_data)
  })
  names(X_scalar) <- scalar_vars

  # Validate dimensions
  T <- if (is.matrix(Y)) nrow(Y) else length(Y)

  # Validate functional predictor dimensions
  if (!all(sapply(X_functional, nrow) == T)) {
    stop("All functional variables must have the same number of observations")
  }

  # Validate scalar predictor dimensions
  if (!all(sapply(X_scalar, length) == T)) {
    stop("All scalar variables must have the same number of observations")
  }

  # Compute Y-related quantities
  Y_gridlength <- ncol(Y)
  Y_grid_orig <- suppressWarnings(as.numeric(colnames(Y)))
  if (any(is.na(Y_grid_orig)) | is.null(colnames(Y))) {
    Y_grid_orig <- 1:Y_gridlength
  }
  Y_range <- c(0, ((Y_gridlength - 1) / Y_gridlength))
  Y_grid <- seq(Y_range[1], Y_range[2], length.out = Y_gridlength)
  Y_bar <- colMeans(Y)

  # Initialize z_hat with intercept
  z_hat <- matrix(1, nrow = T, ncol = 1)

  # Add scalar predictors directly to z_hat
  for (var in scalar_vars) {
    z_hat <- cbind(z_hat, as.matrix(X_scalar[[var]]))
  }

  # Function to process each functional regressor
  process_regressor <- function(X_mat, K, var) {
    # Compute grid-related quantities
    X_gridlength <- ncol(X_mat)
    X_grid_orig <- suppressWarnings(as.numeric(colnames(X_mat)))
    if (any(is.na(X_grid_orig)) | is.null(colnames(X_mat))) {
      X_grid_orig <- 1:X_gridlength
    }
    X_range <- c(0, ((X_gridlength - 1) / X_gridlength))
    X_grid <- seq(X_range[1], X_range[2], length.out = X_gridlength)
    X_bar <- colMeans(X_mat)

    # Covariance and eigendecomposition (reuse a cached one if supplied)
    eigendecomp <- if (!is.null(.ed_cache[[var]])) .ed_cache[[var]] else ed_decomp(X_mat, Y)
    psi_hat <- as.matrix(eigendecomp$vectors[, 1:K])
    lambda_hat <- eigendecomp$values[1:K]

    # Normalize eigenvectors
    norm <- sqrt(colMeans(psi_hat^2))
    psi_hat <- psi_hat / matrix(
      rep(norm, each = nrow(psi_hat)),
      nrow(psi_hat), ncol(psi_hat)
    )
    lambda_hat <- lambda_hat * norm^2

    # Compute scores
    f_hat <- (X_mat - pracma::repmat(X_bar, T, 1)) %*% psi_hat / X_gridlength

    # Compute regressor errors
    epsilon_hat <- X_mat - pracma::repmat(X_bar, T, 1) - f_hat %*% t(psi_hat)

    # Return all computed quantities
    list(
      data = X_mat,
      grid = X_grid_orig,
      mean = X_bar,
      psi = psi_hat,
      lambda = lambda_hat,
      f = f_hat,
      epsilon = epsilon_hat
    )
  }

  # Process functional predictors
  processed_X <- mapply(process_regressor,
    X_mat = X_functional,
    K = K[functional_vars],
    var = functional_vars,
    SIMPLIFY = FALSE
  )

  # Consolidate processed matrices
  Psi_hat <- lapply(processed_X, function(x) x$psi)
  Lambda_hat <- lapply(processed_X, function(x) x$lambda)
  F_hat <- lapply(processed_X, function(x) x$f)
  epsilon_hat <- lapply(processed_X, function(x) x$epsilon)

  # Add functional components to z_hat
  for (f in F_hat) {
    z_hat <- cbind(z_hat, f)
  }

  # Modify get_subset to account for scalar predictors
  get_subset <- function(j, K_values) {
    J <- length(K_values)
    N <- 2 + length(scalar_vars)
    if (j < 1 || j > J) {
      stop(sprintf("j must be between 1 and %d", J))
    }
    start_idx <- N + if (j > 1) sum(K_values[1:(j - 1)]) else 0
    K_j <- K_values[j]
    rows <- start_idx:(start_idx + K_j - 1)
    return(rows)
  }

  # Estimate regression coefficients
  B_hat <- solve(t(z_hat) %*% z_hat) %*% t(z_hat) %*% Y

  # Calculate fitted values and residuals
  Y_hat <- z_hat %*% B_hat
  u_hat <- Y - Y_hat

  # Recover bivariate functional regression coefficients
  beta_hat <- list()
  for (j in seq_along(functional_vars)) {
    subset_indices <- get_subset(j, K)
    beta_hat[[functional_vars[j]]] <- t(B_hat[subset_indices, , drop = F]) %*% t(Psi_hat[[j]])
  }

  # Recover true intercept from alpha_1 star
  intercept <- B_hat[1,]  # First row of B_hat (intercept term)
  for(j in seq_along(functional_vars)) {
    var_name <- functional_vars[j]
    intercept <- intercept - beta_hat[[var_name]] %*% processed_X[[j]]$mean /
      ncol(X_functional[[var_name]])
  }

  # Only compute inference-related quantities if inference = TRUE
  inference_results <- if(inference) {
    # ------------------------------------------------------------------
    # Covariance estimation following Theorem 4.3:
    #   xi_jt(r,s) =  ([Q^-1]_j z_t u_t(r))' Psi_j(s)        (LS part)
    #              +  eps_jt(s) h_jt' B_j(r)                (estimated loadings)
    #              -  Psi_j(s)' [Q^-1]_j D_t(r)             (generated regressors)
    #   D_t(r) = sum_k A_kt h_kt' B_k(r),  A_kt = int m_k(q) eps_kt(q) dq,
    #   m_k(q) = T^-1 sum_tau z_tau eps_k,tau(q)
    #   Omega_j(v,v) = Gamma_0(v,v) + sum_{h=1}^{L_T} (1 - h/(L_T+1)) 2 Gamma_h(v,v)
    # Only the diagonal v = w is computed (all that pointwise SEs require);
    # see bartlett_lrv_diag() for the closed-form evaluation.
    # ------------------------------------------------------------------
    Q_hat <- t(z_hat) %*% z_hat / T
    Q_hat_inv <- solve(Q_hat)

    # Bartlett truncation lag (default L_T = floor(log T), as in the paper)
    L_T <- if (is.null(hac.lag)) floor(log(T)) else as.integer(hac.lag)
    if (length(L_T) != 1 || is.na(L_T) || L_T < 0) {
      stop("'hac.lag' must be NULL or a single non-negative integer")
    }
    L_T <- min(L_T, T - 1)

    Yc <- Y - pracma::repmat(Y_bar, T, 1)                            # T x n_r

    # Quantities for every functional regressor k (independent of j)
    J_fun <- length(functional_vars)
    gamma_hat <- vector("list", J_fun)  # K_k x n_r,  gamma_lk(r)
    H  <- vector("list", J_fun)         # T x K_k,    row t = h_kt'
    HB <- vector("list", J_fun)         # T x n_r,    row t = h_kt' B_k(r)
    A  <- vector("list", J_fun)         # T x M,      row t = A_kt'
    for (k in seq_len(J_fun)) {
      rows_k <- get_subset(k, K)
      gamma_hat[[k]] <- t(F_hat[[k]]) %*% Yc / T
      y_k <- Yc %*% t(gamma_hat[[k]]) / Y_gridlength                # y_lkt = <Y_t - Ybar, gamma_lk>
      H[[k]]  <- sweep(y_k, 2, Lambda_hat[[k]], "/")
      HB[[k]] <- H[[k]] %*% B_hat[rows_k, , drop = FALSE]
      m_k <- t(z_hat) %*% epsilon_hat[[k]] / T                       # M x n_s,k
      A[[k]] <- epsilon_hat[[k]] %*% t(m_k) / ncol(epsilon_hat[[k]]) # int m_k(q) eps_kt(q) dq
    }

    # Diagonal of the Bartlett HAC covariance for regressor j.
    # The influence function is split into a part spanned by Psi_j(s) and a
    # rank-one correction:
    #   xi_jt(r,s) = sum_a Psi_j(s,a) R[t,a,r] + P[t,r] E[t,s],
    #   R[t,a,r] = u_t(r) ([Q^-1]_j z_t)_a
    #              - sum_k ([Q^-1]_j A_kt)_a h_kt' B_k(r)   (LS part + generated regressors)
    #   P[t,r]   = h_jt' B_j(r),  E[t,s] = eps_jt(s)        (estimated loadings)
    # bartlett_lrv_diag() then evaluates the estimator in closed form.
    compute_omega <- function(j) {
      K_j <- unname(K[j])
      rows_j <- get_subset(j, K)
      Q_hat_inv_sub <- Q_hat_inv[rows_j, , drop = FALSE]             # K_j x M
      QZ <- z_hat %*% t(Q_hat_inv_sub)                               # T x K_j, row t = ([Q^-1]_j z_t)'
      QA <- lapply(seq_len(J_fun), function(k) {
        A[[k]] %*% t(Q_hat_inv_sub)                                  # T x K_j, row t = ([Q^-1]_j A_kt)'
      })

      R <- array(0, dim = c(T, K_j, Y_gridlength))
      for (a in seq_len(K_j)) {
        R_a <- QZ[, a] * u_hat                                       # LS part
        for (k in seq_len(J_fun)) {
          R_a <- R_a - QA[[k]][, a] * HB[[k]]                        # generated regressors
        }
        R[, a, ] <- R_a
      }

      bartlett_lrv_diag(R = R, Psi = Psi_hat[[j]],
                        P = HB[[j]], E = epsilon_hat[[j]], L = L_T)
    }

    # Compute Omega for all regressors
    Omega <- lapply(seq_along(functional_vars), compute_omega)
    names(Omega) <- functional_vars

    # Compute z-statistics for each regressor
    # (asymptotically N(0,1) under H0: beta_j(r,s) = 0 by Theorem 4.3)
    z_values <- mapply(function(beta_j, omega_j) {
      sqrt(T) * beta_j / sqrt(omega_j)
    }, beta_j = beta_hat, omega_j = Omega, SIMPLIFY = FALSE)
    names(z_values) <- functional_vars

    # Compute confidence bands for each regressor
    confidence_bands <- mapply(function(beta_j, omega_j) {
      z_crit <- qnorm(1 - ((1 - conf.level)/2))
      std_error <- sqrt(omega_j/T)
      list(
        lower = beta_j - z_crit * std_error,
        upper = beta_j + z_crit * std_error
      )
    }, beta_j = beta_hat, omega_j = Omega, SIMPLIFY = FALSE)
    names(confidence_bands) <- functional_vars

    # Return inference results
    list(
      covariance = Omega,
      z_values = z_values,
      conf_bands = confidence_bands,
      conf_level = conf.level,
      hac_lag = L_T
    )
  } else {
    # Return NULL if inference is FALSE
    NULL
  }

  # Organize input information into a single list
  model_info <- list(
    call = match.call(),
    n_obs = T,
    grid_info = list(
      Y = list(
        data = Y,
        grid = Y_grid_orig,
        length = Y_gridlength,
        mean = Y_bar
      ),
      X = c(
        # Scalar predictors info
        setNames(
          lapply(scalar_vars, function(var) {
            list(
              name = var,
              type = "scalar",
              data = X_scalar[[var]]
            )
          }),
          scalar_vars
        ),
        # Functional predictors info
        setNames(
          lapply(seq_along(functional_vars), function(j) {
            list(
              name = functional_vars[j],
              type = "functional",
              data = processed_X[[j]]$data,
              grid = processed_X[[j]]$grid,
              length = ncol(X_functional[[j]]),
              mean = processed_X[[j]]$mean,
              K = K[j]
            )
          }),
          functional_vars
        )
      )
    )
  )

  # Create final model object
  model <- list(
    info = model_info,
    coefficients = list(
      beta = beta_hat,  # functional coefficients,
      intercept = intercept, # true intercept alpha_1 (not alpha_1 star)
      scalar = if(length(scalar_vars) > 0) {
        # Extract scalar coefficients (intercept and scalar predictors)
        scalar_coef <- B_hat[2:(1 + length(scalar_vars)), , drop = FALSE]
        rownames(scalar_coef) <- scalar_vars
        scalar_coef
      } else {
        NULL
      },
      B = B_hat   # basis coefficients
    ),
    residuals = list(
      Y = u_hat,
      X = lapply(processed_X, function(x) x$epsilon)
    ),
    fitted = list(
      Y = Y_hat,
      factors = list(
        Psi = lapply(processed_X, function(x) x$psi),
        Lambda = lapply(processed_X, function(x) x$lambda),
        F = F_hat
      )
    ),
    inference = inference_results # Add inference results (NULL if inference = FALSE)
  )

  class(model) <- c("flm", "regression")
  return(model)
}
