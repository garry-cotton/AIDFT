source("summary.R")
source("simulation.R")
source("priors.R")

################################################################################
# Model functions used with Easy-ABC R package


################################################################################
# RL-ARD Experiment 1 processes

# Model for experment 1 process using ACR summary

acr.exp1.model = function(theta = NULL) {
    
  Q = c(0,0)
  reward.probs = c(0.8, 0.2)
  n.trials = 52
  sim.df = instantiate.sim.table(n.trials)
  high.prob = which(reward.probs == max(reward.probs))
  a = theta[1]
  alpha = theta[2]
  w_d = theta[3]
  w_s = theta[4]
  t_0 = theta[5]
  v_0 = theta[6]
  s = 1

  for (i in 1:n.trials) {
    v_1 = v_0 + w_d*(Q[1] - Q[2]) + w_s*(Q[1] + Q[2])
    v_2 = v_0 + w_d*(Q[2] - Q[1]) + w_s*(Q[1] + Q[2])
    rt = c(rnorm.inverse(a, v_1, s), 
           rnorm.inverse(a, v_2, s))
    
    # If option 1 chosen
    c = which(rt == min(rt))
    prob = reward.probs[c]
    u = runif(1)
    reward = ifelse(u < prob, 1, 0)
    Q[c] = Q[c] + alpha*(reward - Q[c])
    
    sim.df[i,] = c(
      i,
      NA,
      v_1,
      v_2,
      Q[1],
      Q[2],
      rt[c],
      c,
      c == high.prob,
      reward)
  }
  
  sim.df$trialBin = c(1, rep(1:50, each=5, length.out=50), 10)
  summary = acv.summary(sim.df)
  return(summary)
}

exp1.prior= list(
  list("rprior.a", "dprior.a"),
  list("rprior.alpha", "dprior.alpha"),
  list("rprior.w_d", "dprior.w_d"),
  list("rprior.w_s", "dprior.w_s"),
  list("rprior.t_0", "dprior.t_0"),
  list("rprior.w_d", "dprior.w_d"))

exp1.prior_constraints = "X6 > X3"
  
exp1.sobs = acv.summary(pp.dat) %>% t() %>% as.vector()
summary.weights = c(rep(1, 4), rep(2, 6))

mcmc.results = ABC_mcmc("Marjoram",
         acr.exp1.model,
         exp1.prior,
         exp1.sobs,
         prior_test=exp1.prior_constraints,
         n_rec = 1000,
         dist_weights = summary.weights,
         progress_bar = T)

parameter = mcmc.results$param[21,]
eval(parse(text = gsub("[xX]([0-9]+)", "parameter[\\1]", exp1.prior_constraints)))
gsub("[xX]([0-9]+)", "parameter[\\1]", exp1.prior_constraints)

exp1.sobs
