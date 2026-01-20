install.packages("abc")
require(abc)

n.simulations = 10000
n.pp = length(pps)
pp.counter = 1

for (j in pps) {
  
  pp.obs = dat.arranged %>% filter(pp == j)
  sim = instantiate.sim.table(n.trials)
  S.obs = get.path.metrics(pp.obs)
  S.sim = data.frame(matrix(nrow=n.simulations, ncol=length(S.obs)))
  names(S.sim) = names(S.obs)
  
  # Loop through simulations
  for (i in 1:n.simulations) {
    
    w_d = prior.w_d()
    
    # Draw from priors
    params = list(
      alpha = prior.alpha(),
      a = prior.a(),
      t_0 = prior.t_0(),
      v_0 = prior.v_0(w_d),
      w_d = w_d,
      w_s = prior.w_s(),
      #s = prior.s()
      s = 1)
    
    if (i == 1) {
      # Clear progress
      cat("\f")
      
      # Instantiate params df
      params.sim = data.frame(matrix(nrow=n.simulations, ncol=length(params)))
      names(params.sim) = names(params)
    }
    
    params.sim[i,] = params
    sim = simulate.exp1.process.wald(
      sim, 
      reward.probs, 
      params, 
      n.trials)
    S.sim[i,] = get.path.metrics(sim)
  
    # Print progress
    cat(paste("\r", "PP:", j, "Iteration:", i))
  }
  
  rejection.abc = abc(
    S.obs,
    params.sim,
    S.sim,
    tol = 0.05,
    method="rejection")
  
  pp.posterior = rejection.abc$unadj.values %>% 
    as.data.frame() %>% 
    cbind(pp = j)
  
  if (pp.counter == 1) {
    posteriors = pp.posterior
  }
  else {
    posteriors = posteriors %>% union_all(pp.posterior)
  }
  
  pp.counter = pp.counter + 1
}

n.accepted = pp.posterior %>% count() %>% pull()
n.simulations = 100
posterior.predictive.sims = as.data.frame(matrix(nrow = n.pp * n.trials * n.simulations, ncol = ncol(sim)))
names(posterior.predictive.sims) = names(sim)
posterior.predictive.sims$pp = NA
posterior.predictive.sims$sim = NA
pp.counter = 1

for (j in pps) {
  index.sample = sample(1:n.accepted, n.simulations, replace=T)
  pp.posterior = posteriors %>% filter(pp == j) %>% dplyr::select(-pp)
  sim = instantiate.sim.table(n.trials)
  cat("\f")
  
  for (i in 1:n.simulations) {
    index = index.sample[i]
    params = pp.posterior[index,]
    sim = simulate.exp1.process.wald(
      sim, 
      reward.probs, 
      params, 
      n.trials)
    
    k = (i - 1) * n.trials + (pp.counter - 1) * n.simulations * n.trials + 1
    posterior.predictive.sims[k:(k + n.trials - 1),] = sim %>% cbind(pp = j, sim = i)
    cat(paste("\r Simulating Posterior Predictives -", "PP:", j, "Iteration:", i))
  }

  pp.counter = pp.counter + 1
}

rt.quantiles.obs = dat.arranged %>%
  filter(choiceIsHighP == 1) %>%
  group_by(trialBin, pp) %>%
  summarize(rt = mean(rt)) %>%
  group_by(trialBin) %>%
  summarize(rt10 = quantile(rt, probs=0.1, na.rm=T),
            rt50 = quantile(rt, probs=0.5, na.rm=T),
            rt90 = quantile(rt, probs=0.9, na.rm=T))

rt.quantiles.sim = posterior.predictive.sims %>%
  group_by(pp, trialBin, sim) %>%
  filter(choiceIsHighP == 1, .preserve = T) %>%
  summarize(rt = mean(rt)) %>%
  group_by(trialBin, sim) %>%
  summarize(rt10 = quantile(rt, probs=0.1, na.rm=T),
            rt50 = quantile(rt, probs=0.5, na.rm=T),
            rt90 = quantile(rt, probs=0.9, na.rm=T)) %>%
  group_by(trialBin) %>%
  dplyr::select(-sim) %>%
  summarize_all(~ quantile(.x, na.rm=T, probs=c(0.025, 0.5, 0.975))) %>%
  mutate(boundary = c("2.5%","Median", "97.5%")) %>% 
  pivot_wider(names_from = boundary, values_from = c(rt10, rt50, rt90))

plot(rt.quantiles.obs$rt10, type="l", ylim=c(0.25, 1.25))

for (j in 2:ncol(rt.quantiles.obs)) {
  lines(rt.quantiles.obs[,j])
}

for (j in 1:ncol(rt.quantiles.sim)) {
  lines(rt.quantiles.sim[,j], col=rgb(red=0, green=0, blue=1, alpha=0.2))
}
