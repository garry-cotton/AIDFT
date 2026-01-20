source("auxiliary.R")

require.packages(c("dplyr", "tidyr", "collapse", "twilio", "stringr"))

source("get.data.R")
source("simulation.R")
source("summary.R")

load(file="outputs\acv.summary\abc.mcmc.gaussian.mahalanobis.Rdata")

posterior.medians = abc.results %>%
  select(pp, a, alpha, w_d, w_s, t_0, v_0) %>%
  group_by(pp) %>%
  summarize_all(~median(.))

theta.test = posterior.medians[1,]
theta.test$s = 1

n.simulations = 100
dfsim = simulate.exp1.process.wald(
  theta.test)
n.trials = nrow(dfsim)
dfsims = as.data.frame(matrix(nrow = n.trials * n.simulations * n.pp, 
                              ncol = ncol(dfsim)))
names(dfsims) = names(dfsim)
dfsims$pp = NA
dfsims$sim = NA
posterior.count = abc.results %>% filter(pp == pps[1]) %>% count() %>% pull()
set.seed(1)

for (i in 1:n.pp) {
  
  pp.number = pps[i]
  cat(paste("\r", "Pp:", pp.number))
  theta.posterior = abc.results %>% filter(pp == pp.number)
  index.sample = sample(1:posterior.count, size=n.simulations, replace=T)
  
  for (j in 1:n.simulations) {
    index = index.sample[j]
    theta = theta.posterior[index,]
    #theta = posterior.medians %>% filter(pp == pp.number)
    theta$s = 1
    
    dfsim = simulate.exp1.process.wald(
      theta)
    
    k = (j - 1) * n.trials + (i - 1) * n.simulations * n.trials + 1
    dfsims[k:(k+n.trials-1),] = dfsim %>% mutate(pp=pp.number, sim=j)
  }
}

dfsims %>% 
  filter(trialBin == 1, choiceIsHighP == 1, pp == 7) %>% 
  summarize(mean_rt = mean(rt))

dat.arranged %>% 
  filter(trialBin == 1, choiceIsHighP == 1) %>% 
  group_by(pp) %>%
  summarize(mean_rt = mean(rt))

dfsims %>% 
  filter(trialBin == 1, choiceIsHighP == 1) %>% 
  group_by(pp) %>%
  summarize(mean_rt = mean(rt))

dat.arranged %>%
  filter(choiceIsHighP == 1) %>%
  group_by(trialBin, pp) %>%
  summarize(rt = mean(rt)) %>%
  group_by(trialBin) %>%
  summarize(rt10 = quantile(rt, probs=0.1, na.rm=T),
            rt50 = quantile(rt, probs=0.5, na.rm=T),
            rt90 = quantile(rt, probs=0.9, na.rm=T))

dfsims %>%
  group_by(trialBin, sim, pp) %>%
  filter(choiceIsHighP == 1, .preserve = T) %>%
  summarize(rt = mean(rt), .groups = "drop_last") %>%
  summarize(rt10 = quantile(rt, probs=0.1, na.rm=T),
            rt50 = quantile(rt, probs=0.5, na.rm=T),
            rt90 = quantile(rt, probs=0.9, na.rm=T), .groups = "drop_last") %>%
  select(-sim) %>%
  summarize_all(~ quantile(., na.rm=T, probs=c(0.025, 0.5, 0.975))) %>%
  mutate(boundary = c("2.5%","Median", "97.5%")) %>% 
  pivot_wider(names_from = boundary, values_from = c(rt10, rt50, rt90))

dfsims %>% filter(rt < 0.1)

plot(rts.by.bin[[2]], xlim=c(1,10), ylim=c(0.5,1), type="l")

for (j in 3:ncol(rts.by.bin)) {
  rts.data = rts.by.bin[[j]]
  lines(rts.data)
}

acf(c(2,2,2,2,2,2,2,2), plot=F)

plot(pp.dat %>% group_by(trialBin) %>% summarize(mean_rt = mean(rt, na.rm=T)) %>% select(mean_rt) %>% pull(), type="l")