
################################################################################
# Custom distribution functions
################################################################################

# Non-standard t-distribution
rt.non.standard = function(n, df, mu = 0, tau = 1) {
  t = rt(n, df)
  return(t * tau + mu)
}

dt.non.standard = function(t, df, mu = 0, tau = 1) {
  exponent = (df + 1) / 2
  normalizer = gamma(exponent) / (gamma(df / 2) * sqrt(pi * df) * tau)
  core = (1 + (t - mu)^2 / (df * tau^2))^(-exponent)
  return(normalizer * core)
}

# Inverse Gaussian generator
rnorm.inverse = function(a, v, s) {
  lambda = (a/s)^2
  u = runif(1)
  
  # If no drift then Levy distr with mu = 0, c = lambda
  if (v == 0) {
    return (lambda / qnorm(1 - u/2)^2)
  }
  
  if (v < 0) {
    return (Inf)
  }
  
  # Else, Wald distr
  mu = a/v
  
  z = rnorm(1)
  y = z^2
  x = mu*(1 + (mu*y - sqrt(4*mu*lambda*y + mu^2*y^2))/(2*lambda))
  check = mu/(mu + x)
  
  if (check > u) {
    return(x)
  } else {
    return(mu^2 / x)
  }
}

# Truncated Gaussian generator
rnorm.truncated = function(mean = 0, sd = 1, min = -Inf, max = Inf) {
  repeat {
    x = rnorm(1, mean, sd)
    
    if (x >= min & x <= max)
      break
  }
  
  return(x)
}

dnorm.truncated = function(x, mean = 0, sd = 1, min = -Inf, max = Inf) {
  if (x < min || x > max)
    return(0)
  
  z = pnorm(max, mean, sd) - pnorm(min, mean, sd)
  y = dnorm(x, mean = mean, sd = sd)
  return(y / z)
}

rexp.truncated = function(rate, min = 0, max = Inf) {
  repeat {
    x = rexp(1, rate = rate)
    
    if (x >= min & x <= max)
      break
  }
  
  return(x)
}

dexp.truncated = function(x, rate, min = 0, max = Inf) {
  if (x < min || x > max)
    return(0)
  
  z = pexp(max, rate) - pexp(min, rate)
  y = dexp(x, rate = rate)
  return(y / z)
}

rgamma.truncated = function(shape, scale, min = -Inf, max = Inf) {
  repeat {
    x = rgamma(1, shape = shape, scale = scale)
    
    if (x >= min & x <= max)
      break
  }
  
  return(x)
}

dgamma.truncated = function(shape, scale, min = -Inf, max = Inf) {
  if (x < min || x > max)
    return(0)
  
  z = pgamma(max, shape = shape, scale = scale) -
    pgamma(min, shape = shape, scale = scale)
  y = dgamma(x, shape = shape, scale = scale)
  return (y / z)
}
