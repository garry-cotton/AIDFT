
source("base.distributions.R")

################################################################################
# Prior parameter distributions for ABC methods
################################################################################


################################################################################
# RL-ARD Experiment 1 Priors

# RNGs
rprior.a = function(mean = 0.1) {
  rnorm.truncated(mean, 2, 0)
}

rprior.alpha = function() {
  rexp.truncated(rate = 8, max = 1)
}

rprior.w_d = function(mean = 3) {
  rnorm.truncated(mean, 5, 0)
}

rprior.w_s = function(mean = 0) {
  rnorm.truncated(mean, 3, 0)
}

rprior.t_0 = function(mean = 0.1) {
  rnorm.truncated(mean, 0.5, 0.025, 1)
}

#rprior.v_0 = function(w_d = 0) {
#  mean = w_d + 2
#  rnorm.truncated(mean, 5,  w_d)
#}

rprior.v_0 = function(w_d = 0) {
  runif(1) + w_d
}

rprior.s = function(mean = 1) {
  rgamma(1, mean, mean)
}

rprior.joint = function() {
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
dprior.a = function(x, mean = 0.1) {
  dnorm.truncated(x, mean, 2, 0)
}

dprior.alpha = function(x) {
  dexp.truncated(x, rate = 8, max = 1)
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

dprior.joint = function(x) {
  
  return (
    prod(
      dprior.a(x$a),
      dprior.alpha(x$alpha),
      dprior.w_d(x$w_d),
      dprior.w_s(x$w_s),
      dprior.t_0(x$t_0),
      dprior.v_0(x$v_0, x$w_d)))
}
