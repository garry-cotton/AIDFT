source("auxiliary.R")
source("base.distributions.R")
require.packages("functional")

##################################
#######       PRIORS       #######
##################################

# Wiener Priors #
drift.min = 0
drift.max = 20

diffuse.min = 0
diffuse.max = 10

rprior.wiener.1d = Curry(
  function(drift.min, drift.max, diffuse.min, diffuse.max) {
    list(
      drift = runif(1,
                    drift.min,
                    drift.max),
      diffuse = runif(1, 
                      diffuse.min,
                      diffuse.max)) 
  },
  drift.min = drift.min,
  drift.max = drift.max,
  diffuse.min = diffuse.min,
  diffuse.max = diffuse.max)

dprior.wiener.1d = Curry(
  function(x, drift.min, drift.max, diffuse.min, diffuse.max) { 
    prod(
      dunif(x$drift,
            min = drift.min,
            max = drift.max),
      dunif(x$diffuse, 
            min = diffuse.min,
            max = diffuse.max))
  },
  drift.min = drift.min,
  drift.max = drift.max,
  diffuse.min = diffuse.min,
  diffuse.max = diffuse.max)

domain.wiener.1d = list(
  drift = c(drift.min, drift.max),
  diffuse = c(diffuse.min, diffuse.max))

rprior.wiener.2d = Curry(
  function(rprior.wiener.1d) {
    x1 = rprior.wiener.1d()
    x2 = rprior.wiener.1d()
    corr = runif(1, -1, 1)
    cov.sqrt = sqrt(abs(corr) * x1$diffuse * x2$diffuse) * sign(corr)
    
    list(
      drift.1 = x1$drift,
      drift.2 = x2$drift,
      diffuse.1 = x1$diffuse,
      diffuse.2 = x2$diffuse,
      cov.sqrt = cov.sqrt)
  },
  rprior.wiener.1d = rprior.wiener.1d)

dprior.wiener.2d = Curry(
  function(x, dprior.wiener.1d) { 
    x1 = list(drift = x$drift.1, diffuse = x$diffuse.1)
    x2 = list(drift = x$drift.2, diffuse = x$diffuse.2)
    corr = x$cov.sqrt^2 / (x$diffuse.1 * x$diffuse.2) * sign(x$cov.sqrt)
    
    prod(
      dprior.wiener.1d(x1),
      dprior.wiener.1d(x2),
      dunif(corr, -1, 1))
  },
  dprior.wiener.1d = dprior.wiener.1d)
  

domain.wiener.2d = list(
  drift.1 = domain.wiener.1d$drift,
  drift.2 = domain.wiener.1d$drift,
  diffuse.1 = domain.wiener.1d$diffuse,
  diffuse.2 = domain.wiener.1d$diffuse,
  cov.sqrt = c(-diffuse.max, diffuse.max))

# OU Priors #
theta.min = 0
theta.max = 2

rprior.ou.1d = function() {
  
  list(
    drift = runif(1,
                  drift.min,
                  drift.max),
    diffuse = runif(1, 
                    diffuse.min,
                    diffuse.max),
    theta = runif(1,
                   theta.min,
                   theta.max))
}

dprior.ou.1d = function(x) { 
  prod(
    dunif(x$drift,
          min = drift.min,
          max = drift.max),
    dunif(x$diffuse, 
          min = diffuse.min,
          max = diffuse.max),
    dunif(x$theta,
          min = theta.min,
          max = theta.max))
}

domain.ou.1d = list(
  drift = c(drift.min, drift.max),
  diffuse = c(diffuse.min, diffuse.max),
  theta = c(theta.min, theta.max))

rprior.ou.2d = function() {
  x1 = rprior.ou.1d()
  x2 = rprior.ou.1d()
  corr = runif(1, -1, 1)
  cov.sqrt = sqrt(abs(corr) * x1$diffuse * x2$diffuse) * sign(corr)

  list(
    drift.1 = x1$drift,
    drift.2 = x2$drift,
    diffuse.1 = x1$diffuse,
    diffuse.2 = x2$diffuse,
    cov.sqrt = cov.sqrt,
    theta.1 = x1$theta,
    theta.2 = x2$theta)
}

dprior.ou.2d = function(x) { 
  x1 = list(drift = x$drift.1, diffuse = x$diffuse.1, theta = x$theta.1)
  x2 = list(drift = x$drift.2, diffuse = x$diffuse.2, theta = x$theta.2)
  corr = x$cov.sqrt^2 / (x$diffuse.1 * x$diffuse.2) * sign(x$cov.sqrt)
  
  prod(
    dunif(x1$drift,
          min = drift.min,
          max = drift.max),
    dunif(x1$diffuse, 
          min = diffuse.min,
          max = diffuse.max),
    dunif(x1$theta,
          min = theta.min,
          max = theta.max),
    dunif(x2$drift,
          min = drift.min,
          max = drift.max),
    dunif(x2$diffuse, 
          min = diffuse.min,
          max = diffuse.max),
    dunif(x2$theta,
          min = theta.min,
          max = theta.max),
    dunif(corr, -1, 1))
}

domain.ou.2d = list(
  drift.1 = domain.ou.1d$drift,
  drift.2 = domain.ou.1d$drift,
  diffuse.1 = domain.ou.1d$diffuse,
  diffuse.2 = domain.ou.1d$diffuse,
  cov.sqrt = c(-diffuse.max, diffuse.max),
  theta.1 = domain.ou.1d$theta,
  theta.2 = domain.ou.1d$theta
)

rprior.ou.1d.b = function() {
  
  list(
    drift = runif(1,
                  drift.min,
                  drift.max),
    diffuse = runif(1, 
                    diffuse.min,
                    diffuse.max))
}

dprior.ou.1d.b = function(x) { 
  prod(
    dunif(x$drift,
          min = drift.min,
          max = drift.max),
    dunif(x$diffuse, 
          min = diffuse.min,
          max = diffuse.max))
}

rprior.ou.2d.b = function() {
  x1 = rprior.ou.1d.b()
  x2 = rprior.ou.1d.b()
  corr = runif(1, -1, 1)
  cov.sqrt = sqrt(abs(corr) * x1$diffuse * x2$diffuse) * sign(corr)
  
  list(
    drift.1 = x1$drift,
    drift.2 = x2$drift,
    diffuse.1 = x1$diffuse,
    diffuse.2 = x2$diffuse,
    cov.sqrt = cov.sqrt)
}

dprior.ou.2d.b = function(x) { 
  x1 = list(drift = x$drift.1, diffuse = x$diffuse.1)
  x2 = list(drift = x$drift.2, diffuse = x$diffuse.2)
  corr = x$cov.sqrt^2 / (x$diffuse.1 * x$diffuse.2) * sign(x$cov.sqrt)
  
  prod(
    dunif(x1$drift,
          min = drift.min,
          max = drift.max),
    dunif(x1$diffuse, 
          min = diffuse.min,
          max = diffuse.max),
    dunif(x2$drift,
          min = drift.min,
          max = drift.max),
    dunif(x2$diffuse, 
          min = diffuse.min,
          max = diffuse.max),
    dunif(corr, -1, 1))
}

domain.ou.2d.b = list(
  drift.1 = domain.ou.1d$drift,
  drift.2 = domain.ou.1d$drift,
  diffuse.1 = domain.ou.1d$diffuse,
  diffuse.2 = domain.ou.1d$diffuse,
  cov.sqrt = c(-diffuse.max, diffuse.max))

# Leaky Priors #

rho.min = 1
rho.max = 10

rprior.rho = Curry(
  function(rho.min, rho.max) {
    runif(1, rho.min, rho.max)
  }, 
  rho.min = rho.min, 
  rho.max = rho.max)

dprior.rho = Curry(
  function(x, rho.min, rho.max) {
    dunif(x, rho.min, rho.max)
  },
  rho.min = rho.min,
  rho.max = rho.max)

alpha.min = -1
alpha.max = 0

rprior.leaky.alpha = Curry(
  function(alpha.min, alpha.max) {
    runif(1, alpha.min, alpha.max)
  },
  alpha.min = alpha.min,
  alpha.max = alpha.max)

dprior.leaky.alpha = Curry(
  function(x, alpha.min, alpha.max) {
    dunif(x, alpha.min, alpha.max)
  },
  alpha.min = alpha.min,
  alpha.max = alpha.max)

beta.min = -1
beta.max = 0

rprior.beta = Curry(
  function(alpha, beta.min, beta.max) {
    min = max(beta.min, alpha)
    runif(1, min, beta.max)
  },
  beta.min = beta.min,
  beta.max = beta.max)

dprior.beta = Curry(
  function(x, alpha, beta.min, beta.max) {
    min = max(beta.min, alpha)
    dunif(x, min, beta.max)
  },
  beta.min = beta.min,
  beta.max = beta.max)

lambda.min = 0
lambda.max = 1

rprior.lambda = Curry(
  function(alpha, beta, lambda.min, lambda.max) {
    min = max(abs(alpha), abs(beta), lambda.min)
    runif(1, min, lambda.max)
  },
  lambda.min = lambda.min,
  lambda.max = lambda.max)

dprior.lambda = Curry(
  function(x, alpha, beta, lambda.min, lambda.max) {
    min = max(abs(alpha), abs(beta), lambda.min)
    dunif(x, min, lambda.max)
  },
  lambda.min = lambda.min,
  lambda.max = lambda.max)

rprior.leaky.2d = function() {    
  rho.1 = rprior.rho()
  rho.2 = rprior.rho()
  alpha = rprior.leaky.alpha()
  beta = rprior.beta(alpha)
  lambda = rprior.lambda(alpha, beta)
  
  list(
    rho.1 = rho.1,
    rho.2 = rho.2,
    alpha = alpha,
    beta = beta,
    lambda = lambda)
}

dprior.leaky.2d = function(x) {
  prod(
    dprior.rho(x$rho.1),
    dprior.rho(x$rho.2),
    dprior.leaky.alpha(x$alpha),
    dprior.beta(x$beta, x$alpha),
    dprior.lambda(x$lambda, x$alpha, x$beta)
  )
}

domain.leaky.2d = list(
  rho.1 = c(1, 10),
  rho.2 = c(1, 10),
  alpha = c(-1, 0),
  beta = c(-1, 0),
  lambda = c(0, 1)
)

# Miletic Priors #

# RL-ARD Experiment 1 Priors

# RNGs
rprior.a = function(mean = 3) {
  rnorm.truncated(mean = mean, sd = sqrt(5), 0)
}

#rprior.alpha = function() {
#  pnorm(rnorm(1, mean = -1.6, sd = sqrt(5)))
#}

rprior.alpha = function() {
  rexp.truncated(rate = 10, max = 1)
}

rprior.w_d = function(mean = 9) {
  rnorm.truncated(mean = mean, sd = sqrt(5), 0)
}

rprior.w_s = function(mean = 0) {
  rnorm.truncated(mean = mean, sd = sqrt(3), 0)
}

rprior.t_0 = function(mean = 0.3) {
  rnorm.truncated(mean = mean, sd = sqrt(0.5), 0.025, 1)
}

rprior.v_0 = function(w_d = 0) {
  runif(1) + w_d
}

rprior.s = function(mean = 1) {
  rgamma(1, mean, mean)
}

rprior.miletic = function() {
  w_d = rprior.w_d()
  
  return(
    list(
      a = rprior.a(),
      alpha = rprior.alpha(),
      w_d = w_d,
      w_s = rprior.w_s(),
      t_0 = rprior.t_0(),
      v_0 = rprior.v_0(w_d),
      s = 1))
}

# Densities
dprior.a = function(x, mean = 3) {
  dnorm.truncated(x, mean = mean, sd = sqrt(5), 0)
}

dprior.alpha = function(x) {
  dexp.truncated(x, rate = 10, max = 1)
}

dprior.w_d = function(x, mean = 3) {
  dnorm.truncated(x, mean, 5, 0)
}

dprior.w_s = function(x, mean = 0) {
  dnorm.truncated(x, mean, 3, 0)
}

dprior.t_0 = function(x, mean = 0.1) {
  dnorm.truncated(x, mean, 0.5, 0.025, 1)
}

#dprior.v_0 = function(x, w_d) {
#  mean = w_d + 2
#  dnorm.truncated(x, mean, 5, w_d)
#}

dprior.v_0 = function(x, w_d = 0) {
  dunif(x - w_d)
}

dprior.s = function(x, mean = 1) {
  dgamma(1, mean, mean)
}

dprior.miletic = function(x) {
  
  return (
    prod(
      dprior.a(x$a),
      dprior.alpha(x$alpha),
      dprior.w_d(x$w_d),
      dprior.w_s(x$w_s),
      dprior.t_0(x$t_0),
      dprior.v_0(x$v_0, x$w_d)))
}

