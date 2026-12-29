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