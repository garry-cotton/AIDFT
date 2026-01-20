source("kernels.R")
source("distances.R")

std.rejection.alpha = function(fkernel, dprior, dproposal, theta, distance, tol) {
  K = fkernel(0, tol)
  fkernel(distance, tol) * dprior(theta) / K / dproposal(theta)
}

rejection.sampler = function(dftheta, tol) {
  dftheta %>% 
    rowwise() %>% 
    mutate(abc.accept = abc.alpha > runif(1)) %>%
    ungroup()
}

tolerance.sampler = function(dftheta, tol) {
  n = nrow(dftheta)
  n.tol = min(ceiling(n * tol), n)
  tol = dftheta %>% 
    arrange(abc.distance) %>% 
    select(abc.distance) %>% 
    slice(n.tol) %>% 
    pull()
  
  dftheta %>%
    mutate(abc.accept = abc.distance < tol)
}

# Move this elsewhere
get.abc.results.schema = function(dftheta, n.output) {
  abc.results = as.data.frame(
    matrix(nrow = n.output, ncol = ncol(dftheta)))
  names(abc.results) = names(dftheta)
  abc.results$abc.distance = NA
  abc.results$abc.alpha = NA
  abc.results$abc.accept = NA
  return(abc.results)
}

abc.std.filter = function(dprior,
                               dproposal, 
                               fkernel,
                               fdistance, 
                               fsampler, 
                               falpha, 
                               dftheta,
                               sobs,
                               dfssim, 
                               tol,
                               ...) {

  ellipsis = list(...)
  
  dftheta$abc.distance = apply(
    dfssim %r-% sobs,
    1,
    fdistance)

  dftheta$abc.alpha = apply(
    dftheta,
    1,
    function(x) {
      y = as.list(x);
      falpha(fkernel, dprior, dproposal, y, y$abc.distance, tol)
    })

  dftheta = fsampler(dftheta, tol)
  return(dftheta)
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

normalizer
