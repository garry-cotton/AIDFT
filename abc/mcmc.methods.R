source("abc/kernels.R")
source("abc/distances.R")

mcmc.rejection.alpha = function(dprior, dproposal, fkernel, theta.new, theta.old, distance.new, distance.old, epsilon) {
  
  if (fkernel(distance.old, epsilon) * dprior(theta.old) * dproposal(theta.new) == 0)
    return(0)
  
  min(1, 
    fkernel(distance.new, epsilon) * dprior(theta.new) * dproposal(theta.old) /
      (fkernel(distance.old, epsilon) * dprior(theta.old) * dproposal(theta.new)))
}

# Move this elsewhere
get.abc.results.schema = function(theta, n.output) {
  n = ncol(theta)
  
  if (is.null(n))
    n = length(theta)
  
  abc.results = as.data.frame(
    matrix(nrow = n.output, ncol = n))
  names(abc.results) = names(theta)
  abc.results$abc.distance = NA
  abc.results$abc.alpha = NA
  abc.results$abc.accept = NA
  return(abc.results)
}

theta.new = list()
theta.old = list()
distance.new = 0
distance.old = 0
epsilon = 0

abc.mcmc.filter = function(
    dprior,
    dproposal, 
    fkernel,
    theta.next,
    theta.curr,
    distance.next,
    distance.curr,
    epsilon,
    ...) {
  
  ellipsis = list(...)

  alpha = mcmc.rejection.alpha(dprior, 
                 dproposal, 
                 fkernel, 
                 theta.next,
                 theta.curr,
                 distance.next,
                 distance.curr,
                 epsilon)
  u = runif(1)
  
  theta.new <<- theta.next
  theta.old <<- theta.curr
  distance.new <<- distance.next
  distance.old <<- distance.curr
  epsilon <<- epsilon
  
  return(list(
    alpha = alpha,
    accept = alpha > u))
    
}

# TODO: Use abc R package here.
loclinear.method = function(dprior, dproposal, dftheta, distance, kernel, tol, kernelmax) {
  
}

# TODO: Change to switch.
get.abc.method = function(method) {
  if (method == "rejection") {
    return(rejection.sampler)
  }
  else if (method == "tolerance") {
    return(tolerance.sampler)
  }
  else if (method == "loclinear") {
    return(loclinear.sampler)
  }
  else if (method == "ridge") {
    return(ridge.sampler)
  }
  else if (method == "nnet") {
    return(nnet.sampler)
  }
  else if (method == "cnet") {
    
  }
}
