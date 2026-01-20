simulate.boundary.ou = function(drift, theta, diffuse, t.max, dt = 0.01, x_0 = 0, t_0 = 0) {

  diffuse = as.matrix(diffuse)
  d = ncol(diffuse)
  paths = matrix(ncol = d + 1) %>% as.data.frame()
  names(paths) = c("t", paste0("x", 1:d))
  paths[1,] = c(t_0, rep(x_0, d))
  
  x = x_0
  t = t_0
  i = 2
  
  while (t < t.max) {
    noise = diffuse %*% rnorm(d) * sqrt(dt)
    x = x + theta*(drift - x)*dt + noise
    t = t + dt
    paths[i,] = c(round(t, 2), x)
    i = i + 1
  }
  
  return(paths)
}
