source("priors.R")
source("simulations/simulators.R")
source("simulations/summaries.R")

require(doParallel)
require(MASS)

generate.mcmc.chain = function(
    rprior,
    dlog.likelihood,
    dprior,
    obs,
    n.simulations,
    n.burn.in = 5000,
    n.cores = 8){
  
  prior.data = sapply(1:1000, function(x) {rprior()}) %>% 
    t() %>%
    apply(2, unlist) %>%
    as.data.frame()
  
  std = prior.data %>%
    summarize_all(~sd(.x) / 5)
  
  theta.curr = prior.data %>%
    summarize_all(~mean(.x))
  
  theta.curr <<- theta.curr
  std <<- std

  rproposal = function(theta, std) {
    sapply(names(theta), function(x) {
      rnorm(1, mean = theta[[x]], sd = std[[x]])
    }) %>% as.list()
  }
  
  dproposal = function(x, theta, std) {
    sapply(names(theta), function(y) {
      dnorm(x[[y]], mean = theta[[y]], sd = std[[y]])
    }) %>% prod()
  }
  
  d.theta = ncol(prior.data)

  run.chain = function(config) {
    n.simulations = config[1]
    seed = config[2]
    set.seed(seed)
    i = 1
    n.rejections = 0
    chain = matrix(nrow = n.simulations, ncol = d.theta * 2 + 2) %>%
      as.data.frame()
    names(chain) = c(names(prior.data), 
                     "alpha", 
                     paste0(names(prior.data), ".attempted"),
                     "outside.prior")
    
    cat("Running simulations.\n")
    while (i <= n.simulations) {
      adj.std = std * min(log(n.rejections + 2), 2)
      adj.std <<- adj.std
      n.rejections <<- n.rejections
      theta.new <<- rproposal(theta.curr, adj.std)
      prior.new <<- dprior(theta.new)
      dprop.curr <<- dproposal(theta.curr, theta.new, adj.std)
      dprop.new <<- dproposal(theta.new, theta.curr, adj.std)
      prior.curr <<- dprior(theta.curr)
      
      if (prior.new == 0)
        next
  
      outside.prior = FALSE
      log.prior.proposal <<- log(prior.new) + log(dproposal(theta.curr, theta.new, adj.std)) -
        log(dprior(theta.curr)) - log(dproposal(theta.new, theta.curr, adj.std))
    
      log.likelihood.ratio <<- (dlog.likelihood(theta.new, obs) - 
        dlog.likelihood(theta.curr, obs)) + max(1, n.rejections - 10)

      discriminant = exp(log.likelihood.ratio + log.prior.proposal)
      alpha = min(1, discriminant)
      
      if (alpha == 1) {
        theta.curr = theta.new
        n.rejections = 0
      } else {
        
        u = runif(1)
        if (alpha > u) {
          theta.curr = theta.new
          n.rejections = 0
        } else {
          n.rejections = n.rejections + 1
        }
      }
      
      chain[i,] = c(theta.curr, alpha, theta.new, outside.prior)
      i = i + 1
      cat("\r",paste0("Simulation: ", i))
    }
    
    chain
  }
  
  burn.in.chain = run.chain(c(n.burn.in, 100))
  theta.curr = burn.in.chain[n.burn.in,1:d.theta]
  
  if (n.cores > 1) {
    n.sims.per.core = floor(n.simulations / n.cores)
    n.parallel.sims = rep(n.sims.per.core, n.cores) %>%
      cbind(1:n.cores)
    remainder = n.simulations - sum(n.parallel.sims[,1])
    n.parallel.sims[n.cores,1] = n.parallel.sims[n.cores,1] + remainder
    
    tryCatch({
      registerDoParallel(cores = n.cores)
      chain <- foreach(cfg = iter(n.parallel.sims, by="row"),
                      .combine = rbind,
                      .export = "theta.curr",
                      .packages = "dplyr") %dopar% run.chain(cfg)
      },
      error = function(e) stop(e),
      finally = {registerDoSEQ(); stopImplicitCluster()}
    )
  } else {
    chain = run.chain(c(n.simulations, 1))
  }
  
  chain
}


rprior = rprior.wiener.2d
dprior = dprior.wiener.2d
theta = list(drift.1 = 2, drift.2 = 5, 
             diffuse.1 = 1, diffuse.2 = 2,
             cov.sqrt = 1)
obs = do.call(wiener.sim, theta)
sobs = fwiener.sufficient.summary(obs)

dlog.likelihood.base.wiener.1d = function(theta, obs, dt) {
  quad.var = obs$x1 %>% diff() %>% sum()
  x_N = obs$x1 %>% tail(1)
  x_0 = obs$x1 %>% head(1)
  
  mu = theta$drift
  sigma = theta$diffuse
  C.sigma = N * log(2 * pi * sigma^2 * dt) / 2
  result = - C.sigma - sigma ^ (-2) * (quad.var / (2 * dt) -
    mu * (x_N - x_0) + N * mu^2 * dt / 2)
  
  result
}

dlog.likelihood.wiener.1d = Curry(dlog.likelihood.base.wiener.1d, dt = 0.01)

dlog.likelihood.base.wiener.2d = function(theta, obs, dt) {
  Sigma = matrix(c(theta$diffuse.1, 
                   theta$cov.sqrt, 
                   theta$cov.sqrt, 
                   theta$diffuse.2), 
                 nrow = 2)
  
  det.Sigma = abs(theta$diffuse.1 * theta$diffuse.2 - theta$cov.sqrt^2)
  Sigma.inv = matrix(c(theta$diffuse.2, 
                       - theta$cov.sqrt, 
                       - theta$cov.sqrt,
                       theta$diffuse.1), nrow=2) / det.sigma

  Sigma.inv.sq = sigma.inv %*% sigma.inv
  mu = c(theta$drift.1, theta$drift.2) %>% as.matrix()
  N = nrow(obs)
  C.sigma = N * log(2*pi*dt*det.Sigma)
  data = obs %>% dplyr::select(-t)
  diffs = data %>%
    reframe(across(names(.), diff)) %>% 
    as.matrix()
  x_0 = data %>% head(1) %>% as.matrix() %>% t()
  x_N = data %>% tail(1) %>% as.matrix() %>% t()
  quad.var = diffs %>% apply(1, function(x) {
    t(x) %*% Sigma.inv.sq %*% x}) %>% sum()
  
  c(
    - C.sigma 
    - quad.var / (2 * dt)
    + t(mu) %*% Sigma.inv.sq %*% (x_N - x_0)
    - N * t(mu) %*% Sigma.inv.sq %*% mu * dt / 2)
}

dlog.likelihood.wiener.2d = Curry(dlog.likelihood.base.wiener.2d, dt = 0.01)

dlog.likelihood.base.ou.2d = function(theta, obs, dt) {
  p = 2
  Theta.inv = matrix(
    c(1 / theta$theta.1, 0,
      0, 1 / theta$theta.2),
    nrow = p)
  
  Sigma = matrix(
    c(theta$diffuse.1, theta$cov.sqrt,
      theta$cov.sqrt, theta$diffuse.2),
    nrow = p)
  
  Identity = diag(1, nrow = p)
  e.Theta = function(dt, theta) {
    matrix(
      c(exp(- theta$theta.1 * dt), 0,
        0, exp(- theta$theta.2 * dt)),
      nrow = p)
  }
    
  data = dplyr::select(obs, -t)
  e.Theta.dt = e.Theta(dt, theta)
  e.Theta.2dt = e.Theta(2 * dt, theta)
  mu = matrix(c(theta$drift.1, theta$drift.2), nrow=2)
  mu.ou = as.matrix((obs %>% dplyr::select(-t)) %r-% mu) %*% e.Theta.dt %r+% mu
  Sigma.ou = Sigma %*% Theta.inv %*% (Identity - e.Theta.2dt) %*% Sigma / 2
  Sigma.ou.inv = solve(Sigma.ou)
  N = nrow(data)
  C.sigma.ou = -N * log((2 * pi)^p * det(Sigma.ou)) / 2
  sum = 0
  
  for (i in 1:N) {
    x.i = t(data[i,])
    mu.ou = mu + e.Theta.dt %*% (x_i - mu)
    sum = sum - c(t(x.i) %*% Sigma.ou.inv %*% x.i 
      - 2 * t(x.i) %*% Sigma.ou.inv %*% mu.ou
      + t(mu.ou) %*% Sigma.ou.inv %*% mu.ou) / 2
    
  }

  C.sigma.ou + sum
}
