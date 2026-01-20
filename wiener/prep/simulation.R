simulate.boundary.wiener = function(drift, diffuse, t.max, dt = 0.01, x_0 = 0, t_0 = 0) {

  diffuse = as.matrix(diffuse)
  d = ncol(diffuse)
  paths = matrix(ncol = d + 1) %>% as.data.frame()
  names(paths) = c(paste0("x", 1:d), "t")
  paths[1,] = c(rep(x_0, d), t_0)
  
  x = x_0
  t = t_0
  i = 2
  
  while (t < t.max) {
    noise = diffuse %*% rnorm(d) * sqrt(dt)
    x = x + drift*dt + noise
    t = t + dt
    paths[i,] = c(x, round(t, 2))
    i = i + 1
  }
  
  return(paths)
}

cut.wiener = function(data, t.length, dt) {
  t.max = tail(data$t, 1)
  breaks = seq(0, t.max, t.length)
  n.length = t.length / dt
  n.cuts = floor(t.max / t.length)
  
  data.aug = data %>% 
    mutate(
      t = round(t, 2), 
      bin = cut(t, breaks = breaks, right=F), 
      bin.timestamp = round(t %% t.length, 2))
  
  data.aug = data.aug %>% 
    filter(bin.timestamp == 0) %>% 
    select(x1, bin) %>%
    rename(x1_0 = x1) %>%
    right_join(
      data.aug,
      by = join_by(bin)) %>%
    mutate(x1 = x1 - x1_0) %>%
    select(-c(x1_0, t, bin)) %>%
    rename(t = bin.timestamp)
  
  data.cuts = list()
  
  for (i in 1:n.cuts) {
    interval = (n.length * (i - 1) + 1):(n.length * i)
    data.cuts[[i]] = data.aug[interval,]
  }
  
  return(data.cuts)
}
