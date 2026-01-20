
source("Table Instantiation.R") # Replace this soon
source("base.distributions.R")

################################################################################
# Simulates various stochastic processes for ABC methods


################################################################################
# RL-ARD Experiment 1 processes

# Simulates RL-ARD model with Experiment 1 configuration (Militic et al 2021) using Euler-Maruyama SDE discretization.
# Mainly used as a sense check for the Wald simulator.

simulate.exp1.process = function(theta) {
  Q = c(0,0)
  dt = 0.0025
  reward.probs = c(0.8, 0.2)
  n.trials = 52
  sim.df = instantiate.sim.table(n.trials)
  high.prob = which(reward.probs == max(reward.probs))
  
  if (length(intersect(class(theta), c("list", "data.frame"))) > 0) {
    a = theta$a
    alpha = theta$alpha
    w_d = theta$w_d
    w_s = theta$w_s
    t_0 = theta$t_0
    v_0 = theta$v_0
    s = theta$s
  } else {
    a = theta[1]
    alpha = theta[2]
    w_d = theta[3]
    w_s = theta[4]
    t_0 = theta[5]
    v_0 = theta[6]
    s = theta[7]
  }
  
  # For each trial
  for (i in 1:n.trials) {
    v_1 = v_0 + w_d*(Q[1] - Q[2]) + w_s*(Q[1] + Q[2])
    v_2 = v_0 + w_d*(Q[2] - Q[1]) + w_s*(Q[1] + Q[2])
    t = t_0
    x = c(0,0)
    
    # Perform Euler method
    while (max(x) < theta$a) {
      x[1] = x[1] + v_1*dt + rnorm(1)*s*sqrt(dt)
      x[2] = x[2] + v_2*dt + rnorm(1)*s*sqrt(dt)
      t = t + dt
    }
    
    # Get result
    c = which(x == max(x))
    prob = reward.probs[c]
    rt = t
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
      rt,
      c,
      c == high.prob,
      reward)
  }
  
  sim.df$trialBin = c(1, rep(1:50, each=5, length.out=50), 10)
  return(sim.df)
}

# Simulates RL-ARD model with Experiment 1 configuration (Militic et al 2021) using Wald distribution.
simulate.exp1.process.wald = function(theta) {
  
  # Loop through trials  
  Q = c(0,0)
  reward.probs = c(0.8, 0.2)
  n.trials = 52
  sim.df = instantiate.sim.table(n.trials)
  high.prob = which(reward.probs == max(reward.probs))
  
  if (length(intersect(class(theta), c("list", "data.frame"))) > 0) {
    a = theta$a
    alpha = theta$alpha
    w_d = theta$w_d
    w_s = theta$w_s
    t_0 = theta$t_0
    v_0 = theta$v_0
    s = theta$s
  } else {
    a = theta[1]
    alpha = theta[2]
    w_d = theta[3]
    w_s = theta[4]
    t_0 = theta[5]
    v_0 = theta[6]
    s = theta[7]
  }
  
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
      rt[c] + t_0,
      c,
      c == high.prob,
      reward)
  }
  
  sim.df$trialBin = c(1, rep(1:50, each=5, length.out=50), 10)
  return(sim.df)
}
