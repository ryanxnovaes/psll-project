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