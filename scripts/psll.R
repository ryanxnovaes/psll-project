# ============================================================
# Power series normalizing function
# ============================================================

# Parameters:
#   theta : power series parameter
#   model : power series distribution
#   n     : number of trials (binomial model)
#   k     : shape parameter (negative binomial model)
#   d     : 0 for A(theta), 1 for A'(theta)
#
# Parameter restrictions:
#   Bernoulli : theta > 0
#   Binomial  : theta > 0, n in {1, 2, ...}
#   Poisson   : theta > 0
#   NBinom    : 0 < theta < 1, k > 0
#   Geometric : 0 < theta < 1
#
# Output:
#   A(theta)  if d = 0
#   A'(theta) if d = 1

# --- Power series normalizing function ----------------------

dps <- function(theta, model = c("bernoulli", "binomial", "poisson", 
                                 "nbinom", "geometric"),
                n = 1, k = 1, d = 0) {
  
  model <- match.arg(model)
  
  # Parameter restrictions
  if (any(theta <= 0) || any(!is.finite(theta))) {
    stop("theta must be positive and finite.")
  }
  
  if (!d %in% c(0, 1)) {
    stop("d must be either 0 or 1.")
  }
  
  # Model-specific normalizing function or its first derivative
  if (model == "bernoulli") {
    
    if (d == 0) {
      A <- 1 + theta
    } else {
      A <- rep(1, length(theta))
    }
    
  } else if (model == "binomial") {
    
    if (length(n) != 1 || n <= 0 || n != floor(n)) {
      stop("n must be a positive integer.")
    }
    
    if (d == 0) {
      A <- (1 + theta)^n
    } else {
      A <- n * (1 + theta)^(n - 1)
    }
    
  } else if (model == "poisson") {
    
    A <- exp(theta)
    
  } else if (model == "nbinom") {
    
    if (any(theta >= 1) || k <= 0) {
      stop("Require 0 < theta < 1 and k > 0.")
    }
    
    if (d == 0) {
      A <- (1 - theta)^(-k)
    } else {
      A <- k * (1 - theta)^(-k - 1)
    }
    
  } else if (model == "geometric") {
    
    if (any(theta >= 1)) {
      stop("Require 0 < theta < 1.")
    }
    
    if (d == 0) {
      A <- (1 - theta)^(-1)
    } else {
      A <- (1 - theta)^(-2)
    }
  }
  
  A
}

# ============================================================
# Power series log-logistic regression model
# ============================================================

# Parameters:
#   t     : observed survival times
#   delta : censoring indicator (1 = event, 0 = censored)
#   X     : covariate matrix
#   beta  : regression coefficients
#   mu    : log-logistic shape parameter
#   sigma : log-logistic scale parameter
#   model : power series distribution
#   n     : number of trials (binomial model)
#   k     : shape parameter (negative binomial model)
#
# Output:
#   loglik : log-likelihood evaluated at the given parameters

# --- Regression parameter -----------------------------------
theta_psll <- function(X, beta,
                       model = c("bernoulli", "binomial", "poisson",
                                 "nbinom", "geometric")) {
  
  model <- match.arg(model)
  
  X <- as.matrix(X)
  
  # Check dimensions
  if (ncol(X) != length(beta)) {
    stop("The number of columns in X must equal length(beta).")
  }
  
  if (any(!is.finite(X)) || any(!is.finite(beta))) {
    stop("X and beta must contain finite values.")
  }
  
  # Linear predictor
  eta <- drop(X %*% beta)
  
  # Link function
  if (model %in% c("nbinom", "geometric")) {
    theta <- plogis(eta)
  } else {
    theta <- exp(eta)
  }
  
  theta
}

# --- Log-likelihood function -------------------------------
lpsll <- function(t, delta, X, beta, mu, sigma,
                  model = c("bernoulli", "binomial", "poisson",
                            "nbinom", "geometric"),
                  n = 1, k = 1) {
  
  model <- match.arg(model)
  
  # Check data
  X <- as.matrix(X)
  
  if (length(t) != length(delta) || nrow(X) != length(t)) {
    stop("Incompatible dimensions among t, delta and X.")
  }
  
  if (any(t <= 0) || any(!is.finite(t))) {
    stop("t must be positive and finite.")
  }
  
  if (any(!delta %in% c(0, 1))) {
    stop("delta must contain only 0 and 1.")
  }
  
  if (any(!is.finite(X)) || any(!is.finite(beta))) {
    stop("X and beta must contain finite values.")
  }
  
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  # Regression parameter
  theta <- theta_psll(X, beta, model)
  
  # Number of observed events
  r <- sum(delta)
  
  # Latent log-logistic survival function
  S <- 1 / (1 + (t / sigma)^mu)
  
  # Log-likelihood
  loglik <-
    r * (log(mu) - mu * log(sigma)) + sum(delta * log(theta)) +
    (mu - 1) * sum(delta * log(t)) - 2 * sum(delta * log1p((t / sigma)^mu)) +
    sum(delta * log(dps(theta * S, model, n, k, d = 1))) +
    sum((1 - delta) * log(dps(theta * S, model, n, k, d = 0))) -
    sum(log(dps(theta, model, n, k, d = 0)))
  
  loglik
}

# --- Negative log-likelihood function -----------------------
nll_psll <- function(par, t, delta, X, model,
                     n = 1) {
  
  model <- match.arg(model, c("bernoulli", "binomial", "poisson",
                              "nbinom", "geometric"))
  
  p <- ncol(as.matrix(X))
  
  # Extract regression parameters
  beta <- par[seq_len(p)]
  
  # Extract positive distributional parameters
  mu <- exp(par[p + 1])
  sigma <- exp(par[p + 2])
  
  # Estimate k freely for the negative binomial model
  if (model == "nbinom") {
    k <- exp(par[p + 3])
  } else {
    k <- 1
  }
  
  # Parameter validity
  if (any(!is.finite(par)) || !is.finite(mu) || !is.finite(sigma) ||
      mu <= 0 || sigma <= 0) {
    return(1e100)
  }
  
  if (model == "nbinom" && (!is.finite(k) || k <= 0)) {
    return(1e100)
  }
  
  # Evaluate log-likelihood
  ll <- tryCatch(
    lpsll(
      t = t,
      delta = delta,
      X = X,
      beta = beta,
      mu = mu,
      sigma = sigma,
      model = model,
      n = n,
      k = k
    ),
    error = function(e) NA_real_
  )
  
  if (length(ll) != 1 || !is.finite(ll)) {
    return(1e100)
  }
  
  -ll
}

# --- Power series log-logistic model estimation -------------
fit_psll <- function(t, delta, X,
                     model = c("bernoulli", "binomial",
                               "poisson", "nbinom", "geometric"),
                     beta_start = NULL,
                     mu_start = 1,
                     sigma_start = 5,
                     k_start = 1,
                     n = 1,
                     method = "BFGS",
                     hessian = TRUE,
                     control = list(maxit = 10000)) {
  
  model <- match.arg(model)
  
  X <- as.matrix(X)
  
  # Check data
  if (length(t) != length(delta) ||
      nrow(X) != length(t)) {
    stop("Incompatible dimensions among t, delta and X.")
  }
  
  if (ncol(X) == 0) {
    stop("X must contain at least one column.")
  }
  
  if (any(!is.finite(t)) || any(t <= 0)) {
    stop("t must be positive and finite.")
  }
  
  if (anyNA(delta) || any(!delta %in% c(0, 1))) {
    stop("delta must contain only 0 and 1.")
  }
  
  if (any(!is.finite(X))) {
    stop("X must contain finite values.")
  }
  
  # Starting values
  if (is.null(beta_start)) {
    beta_start <- rep(0, ncol(X))
  }
  
  if (length(beta_start) != ncol(X) ||
      any(!is.finite(beta_start))) {
    stop("Invalid beta_start.")
  }
  
  if (length(mu_start) != 1 || !is.finite(mu_start) ||
      mu_start <= 0 ||
      length(sigma_start) != 1 || !is.finite(sigma_start) ||
      sigma_start <= 0) {
    stop("mu_start and sigma_start must be positive finite scalars.")
  }
  
  if (model == "nbinom" &&
      (length(k_start) != 1 || !is.finite(k_start) ||
       k_start <= 0)) {
    stop("k_start must be a positive finite scalar.")
  }
  
  # Parameter names
  p <- ncol(X)
  
  if (is.null(colnames(X))) {
    beta_names <- paste0("b", 0:(p - 1))
  } else {
    beta_names <- make.unique(
      paste0("b", 0:(p - 1), "_",
             make.names(colnames(X)))
    )
  }
  
  # Initial parameter vector
  par_start <- c(
    setNames(beta_start, beta_names),
    mu = log(mu_start),
    sigma = log(sigma_start)
  )
  
  # Add k for the negative binomial model
  if (model == "nbinom") {
    par_start <- c(par_start, k = log(k_start))
  }
  
  # Maximum likelihood estimation
  opt <- stats::optim(
    par = par_start,
    fn = nll_psll,
    t = t,
    delta = delta,
    X = X,
    model = model,
    n = n,
    method = method,
    control = control,
    hessian = hessian
  )
  
  # Extract estimates
  beta_hat <- opt$par[beta_names]
  mu_hat <- exp(opt$par["mu"])
  sigma_hat <- exp(opt$par["sigma"])
  
  if (model == "nbinom") {
    k_hat <- exp(opt$par["k"])
  } else {
    k_hat <- NULL
  }
  
  # Number of estimated parameters
  npar <- length(opt$par)
  
  # Log-likelihood
  loglik <- -opt$value
  
  # Covariance matrix and standard errors
  vcov_par <- matrix(
    NA_real_,
    nrow = npar,
    ncol = npar,
    dimnames = list(names(opt$par), names(opt$par))
  )
  
  se_par <- setNames(rep(NA_real_, npar), names(opt$par))
  
  if (hessian && opt$convergence == 0) {
    
    eig <- tryCatch(
      eigen(
        opt$hessian,
        symmetric = TRUE,
        only.values = TRUE
      )$values,
      error = function(e) NA_real_
    )
    
    if (all(is.finite(eig)) && all(eig > 0)) {
      
      vcov_par <- tryCatch(
        solve(opt$hessian),
        error = function(e) {
          matrix(
            NA_real_,
            npar,
            npar,
            dimnames = list(names(opt$par), names(opt$par))
          )
        }
      )
      
      if (all(is.finite(vcov_par))) {
        se_par <- setNames(
          sqrt(pmax(diag(vcov_par), 0)),
          names(opt$par)
        )
      }
    }
  }
  
  # Delta method for transformed parameters
  se_beta <- se_par[beta_names]
  
  se_mu <- mu_hat * se_par["mu"]
  se_sigma <- sigma_hat * se_par["sigma"]
  
  if (model == "nbinom") {
    se_k <- k_hat * se_par["k"]
  } else {
    se_k <- NULL
  }
  
  # Information criteria
  AIC <- -2 * loglik + 2 * npar
  BIC <- -2 * loglik + log(length(t)) * npar
  
  # Parameter estimates
  estimates <- c(
    beta_hat,
    mu = mu_hat,
    sigma = sigma_hat
  )
  
  standard_errors <- c(
    se_beta,
    mu = se_mu,
    sigma = se_sigma
  )
  
  if (model == "nbinom") {
    estimates <- c(estimates, k = k_hat)
    standard_errors <- c(standard_errors, k = se_k)
  }
  
  # Return results
  result <- list(
    model = model,
    estimates = estimates,
    standard_errors = standard_errors,
    beta = beta_hat,
    mu = unname(mu_hat),
    sigma = unname(sigma_hat),
    k = if (is.null(k_hat)) NULL else unname(k_hat),
    logLik = loglik,
    AIC = AIC,
    BIC = BIC,
    npar = npar,
    vcov = vcov_par,
    optim = opt,
    convergence = opt$convergence,
    message = opt$message
  )
  
  class(result) <- "fit_psll"
  
  result
}
