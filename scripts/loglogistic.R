# ============================================================
# Log-logistic distribution
# ============================================================

# Parameters:
#   mu    : shape parameter, mu > 0
#   sigma : scale parameter, sigma > 0
#
# Parameter space:
#   (mu, sigma) in (0, Inf) x (0, Inf)
#
# Support:
#   z > 0
#
# Probability density function:
#   f(z) = (mu / sigma) * (z / sigma)^(mu - 1) /
#          [1 + (z / sigma)^mu]^2
#
# Cumulative distribution function:
#   F(z) = 1 / [1 + (sigma / z)^mu]
#
# Survival function:
#   S(z) = 1 / [1 + (z / sigma)^mu]

#
# ============================================================

# --- Probability density function ---------------------------
dloglogis <- function(z, mu, sigma, log = FALSE) {
  
  # Parameter restrictions
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  log_density <- log(mu) + (mu - 1) * log(z) - 
    mu * log(sigma) - 2 * log1p((z / sigma)^mu)
  
  if (log) {
    return(log_density)
  }
  
  exp(log_density)
}

# --- Cumulative distribution function -----------------------
ploglogis <- function(z, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  
  # Parameter restrictions
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  cdf <- plogis(mu * (log(z) - log(sigma)))
  
  if (!lower.tail) {
    cdf <- 1 - cdf
  }
  
  if (log.p) {
    return(log(cdf))
  }
  
  cdf
}

# --- Survival function --------------------------------------
sloglogis <- function(z, mu, sigma, log = FALSE) {
  
  # Parameter restrictions
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  log_survival <- -log1p((z / sigma)^mu)
  
  if (log) {
    return(log_survival)
  }
  
  exp(log_survival)
}

# --- Quantile function --------------------------------------
qloglogis <- function(p, mu, sigma, lower.tail = TRUE, log.p = FALSE) {
  
  # Parameter restrictions
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  if (log.p) {
    p <- exp(p)
  }
  
  if (!lower.tail) {
    p <- 1 - p
  }
  
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    stop("p must be between 0 and 1.")
  }
  
  sigma * exp((log(p) - log1p(-p)) / mu)
}

# --- Random number generation -------------------------------
rloglogis <- function(n, mu, sigma) {
  
  # Parameter restrictions
  if (any(mu <= 0) || any(sigma <= 0)) {
    stop("mu and sigma must be positive.")
  }
  
  if (length(n) != 1L || n < 0 || n != as.integer(n)) {
    stop("'n' must be a non-negative integer.")
  }
  
  u <- runif(n)
  
  sigma * exp((log(u) - log1p(-u)) / mu)
}
