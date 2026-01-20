plot.outputs = function(x, sims, lm, dt) {
  t.x = length(x) * dt
  max.t.sim = sims %>% 
    group_by(sim) %>%
    summarize(n = n()) %>%
    ungroup() %>%
    summarize(max.n = max(n)) * dt
  t.max = max(t.x, max.t.sim)
  t = seq(0, t.max, by=dt)
  
  if (t.max > t.x) {
    x = c(x, rep(NA, (t.max - t.x) / dt))
  }
  
  plot(t, x, type="l")
  abline(lm)
  
  n.sim = max(sims$sim)
  
  for (i in 1:n.sim) {
    x = sims %>% filter(sim == i) %>% select(x)
    lines(x, col = rgb(red=0, green=0, blue=0, alpha=0.15))
  }
  
  mean.sim = sims %>% 
    group_by(sim) %>%
    summarize(x = mean(x)) %>%
    select(x)
  lines(mean.sim, col = rgb(red=0, green=0, blue=1))
}
