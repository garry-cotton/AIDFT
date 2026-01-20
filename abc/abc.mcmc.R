source("auxiliary.R")
source("abc/abc.auxiliary.R")
source("abc/mcmc.methods.R")

require.packages("dplyr", "MASS")

normalizer.g = NULL
test = NULL
sim.g = NULL

initialize.mcmc.chain = function(
    rproposal,
    rsim,
    fsummary,
    fdistance,
    fkernel,
    sobs,
    epsilon) {
  
  repeat {
    
    sim.results = run.transition.simulation(
      rproposal = rproposal,
      rsim = rsim,
      fsummary = fsummary)
    
    theta.curr = sim.results$theta
    ssim.curr = sim.results$ssim
    sdifference.curr = ssim.curr - sobs
    distance.curr = fdistance(sdifference.curr)
    distance.curr <<- distance.curr
    theta.curr <<- theta.curr
    
    # Amendment to include prior for modified Marjoram proposal.
    k = fkernel(distance.curr, epsilon) * dprior(theta.curr)
    
    if (k > 0)
      return(
        list(
          theta = theta.curr,
          ssim = ssim.curr,
          distance = distance.curr,
          K = k))
  }
}

get.mcmc.step = function(
    dprior, 
    dproposal,
    fkernel,
    theta.curr,
    theta.next,
    distance.curr,
    distance.next,
    epsilon) {
  
  filter.result = abc.mcmc.filter(
    dprior = dprior,
    dproposal = dproposal,
    fkernel = fkernel,
    theta.next = theta.next,
    theta.curr = theta.curr,
    distance.next = distance.next,
    distance.curr = distance.curr,
    epsilon = epsilon)
  
  accept = filter.result$accept
  alpha = filter.result$alpha
  
  if (accept) {
    theta.curr = theta.next
    distance.curr = distance.next
  }
  
  return(list(
    theta = theta.curr,
    distance = distance.curr,
    alpha = alpha,
    accept = accept))
}

apply.mcmc.filter = function(
    dfssim,
    dftheta,
    rproposal,
    rsim,
    dproposal,
    dprior,
    fsummary,
    sobs,
    epsilon,
    kernel,
    distance) {
  
  # Get required functions
  dfdifference = dfssim %r-% sobs
  dfdifference <<- dfdifference
  fdistance = get.abc.distance(distance, dfdifference)
  fkernel = get.abc.kernel(kernel.name)
  fdistance <<- fdistance
  fkernel <<- fkernel
  
  # Get starting particle
  chain.start = initialize.mcmc.chain(
    rproposal = rproposal,
    rsim = rsim,
    fsummary = fsummary,
    fdistance = fdistance,
    fkernel = fkernel,
    sobs = sobs,
    epsilon = epsilon)
  
  theta.curr = chain.start$theta
  ssim.curr = chain.start$ssim
  distance.curr = chain.start$distance

  # Setup dataframe
  n.simulations = nrow(dfssim)
  dim.theta = length(theta.curr)
  abc.results = matrix(nrow = n.simulations, ncol = dim.theta + 3) %>%
    as.data.frame()
  names(abc.results) = c(names(theta.curr), "abc.distance", "abc.alpha", "abc.K")
  
  dfssim.results = matrix(nrow = n.simulations, ncol = ncol(dfssim)) %>%
    as.data.frame()
  names(dfssim.results) = names(dfssim)
  
  # Further initial settings
  alpha.curr = 1
  accepted.jumps = 0
  
  # Apply MCMC filter
  for (i in 1:n.simulations) {
    ssim.next = dfssim[i,]
    theta.next = dftheta[i,]
    sdifference = ssim.next - sobs
    distance.next = fdistance(sdifference)
    
    step = get.mcmc.step(
      dprior = dprior,
      dproposal = dproposal,
      fkernel = fkernel,
      theta.curr = theta.curr,
      theta.next = theta.next,
      distance.curr = distance.curr,
      distance.next = distance.next,
      epsilon = epsilon)
    
    if (step$accept) {
      accepted.jumps = accepted.jumps + 1
      ssim.curr = ssim.next
      alpha.curr = step$alpha
    }
    
    theta.curr = step$theta
    distance.curr = step$distance
    K.curr = fkernel(distance.curr, epsilon)
    
    cat("\rSample:", i, "/", n.simulations, "; Accepted jumps:", accepted.jumps)
    abc.results[i,] = c(theta.curr, distance.curr, alpha.curr, K.curr)
    dfssim.results[i,] = ssim.curr
  }
  
  cat("\n")
  cat("\r", "Completed chain of", i, "samples.", "\n")
  
  return(
    list(
      abc.results = abc.results,
      dfssim = dfssim.results,
      sobs = sobs))
}

generate.mcmc.chain = function(
    rproposal,
    rsim,
    dproposal,
    dprior,
    fsummary,
    sobs,
    n.simulations,
    epsilon,
    kernel,
    distance,
    constraints = NULL) {
  
  theta.test = rproposal()
  dim.theta = length(theta.test)
  
  dftheta = matrix(nrow = n.simulations, ncol = dim.theta) %>%
    as.data.frame()
  names(dftheta) = names(theta.test)
  
  dfssim = matrix(nrow = n.simulations, ncol = ncol(sobs)) %>%
    as.data.frame()
  names(dfssim) = names(sobs)
  
  cat("\r", "Generating", n.simulations, "simulations", "\n")
  for (i in 1:n.simulations) {
    sim.result = run.transition.simulation(
      rproposal,
      rsim,
      fsummary,
      constraints)
    
    cat("\r", "ABC-MCMC simulation:", i)
    dftheta[i,] = sim.result$theta
    dfssim[i,] = sim.result$ssim
  }
  
  dftheta <<- dftheta
  dfssim <<- dfssim
  
  cat("\n")
  
  chain = apply.mcmc.chain(
    dfssim = dfssim,
    dftheta = dftheta,
    rproposal = rproposal,
    rsim = rsim,
    dproposal = dproposal,
    dprior = dprior,
    fsummary = fsummary,
    sobs = sobs,
    epsilon = epsilon,
    kernel = kernel,
    distance = distance)    

  return(chain)
}

run.transition.simulation = function(
    rproposal, 
    rsim, 
    fsummary, 
    constraints = NULL) {

  simulate = T
  
  while (simulate) {
    # Run simulation
    theta = rproposal()
    sim = do.call(rsim, theta)
    simulate = is.null(sim)
  }
  
  # Generate summary stats
  sim.g <<- sim
  ssim <<- fsummary(data = sim)

  out = list()
  out$theta = theta
  out$ssim = ssim
  return(out)
}

get.thinned.chain = function(
    chain,
    n.thinning) {
  
  n.chain = nrow(chain)
  thinning.indices = seq(1, n.chain, by = n.thinning)
  chain[thinning.indices,]
}

# pp.posterior = rejection.abc$unadj.values %>% 
#   as.data.frame() %>% 
#   cbind(pp = j)
# 
# if (pp.counter == 1) {
#   posteriors = pp.posterior
# }
# else {
#   posteriors = posteriors %>% union_all(pp.posterior)
# }
# 
# pp.counter = pp.counter + 1