fmodel = function(theta) {
  
  library(dplyr)
  library(moments)
  
  wiener.sim.EasyABC = function(..., t.max = 20, dt = 0.01, x_0 = 0, t_0 = 0) {
    
    ellipsis = list(...)
    params = names(ellipsis)
    drift.idx = which(substr(params, 1, 5) == "drift")
    diffuse.idx = which(substr(params, 1, 7) == "diffuse")
    cov.idx = which(substr(params, 1, 3) == "cov")
    
    drift = unlist(ellipsis[drift.idx])
    diffuse = unlist(ellipsis[diffuse.idx])
    cov =   unlist(ellipsis[cov.idx])
    d = length(diffuse)
    
    diffuse.mat = arrays.to.sym.matrix(diffuse, cov)
    
    paths = as.data.frame(matrix(ncol = d + 1))
    names(paths) = c("t", paste0("x", 1:d))
    paths[1,] = c(t_0, rep(x_0, d))
    dp = ceiling(-log(dt, 10))
    
    x = x_0
    t = t_0
    i = 2
    
    while (t < t.max) {
      noise = diffuse.mat %*% rnorm(d) * sqrt(dt)
      x = x + drift*dt + noise
      t = t + dt
      paths[i,] = c( round(t, dp), x)
      i = i + 1
    }
    
    return(paths)
  }
  
  arrays.to.sym.matrix = function(diag, upper.tri) {
    d = length(diag)
    mat = matrix(0, nrow = d, ncol = d)
    
    for (i in 1:d) {
      mat[i,i] = diag[i]
    }
    
    if (d > 1) {
      
      if (length(upper.tri) == 0)
        upper.tri = rep(0, (d-1)*d/2)
      
      k = 1
      upper.tri.mat = matrix(0, nrow = d, ncol = d)
      
      for (i in 1:(d-1)) {
        j = d - i
        upper.tri.mat[i, (i+1):d] = upper.tri[k:(k+j-1)]
        k = k + j
      }
      
      mat = mat + upper.tri.mat + t(upper.tri.mat)
    }
    
    mat
  }
  
  acf.summary = function(path, dt, thinning = 20, cov=FALSE) {
    d = ncol(path)
    names = paste0("x", 1:d)
    acf.idx.mult = c(1)
    lag.max = 2 / dt
    first.sample = seq(thinning, lag.max, by = thinning)
    
    if (d > 1) {
      
      acf.idx.mult = append(acf.idx.mult, 1 + (d+1)*(1:(d-1)))
      
      for (i in 1:(d-1)) {
        for (j in (i+1):d) {
          names = append(names, paste0("x", i, "x", j))
        }
      }
      
      corr.idx.mult = c()
      
      for (i in 1:(d-1)) {
        j = acf.idx.mult[i]
        end = i * d
        
        if (j < end)
          corr.idx.mult = append(corr.idx.mult, (j+1):end)
      }
      
      acf.idx.mult = append(acf.idx.mult, corr.idx.mult)
    }
    
    sample = c()
    
    for (j in acf.idx.mult)
      sample = append(sample, first.sample + lag.max * (j - 1))
    
    final.names = c()
    
    for (name in names){
      final.names = append(final.names, paste0(name, ".lag.", first.sample))
    }
    
    type = ifelse(cov, "covariance", "correlation")
    acf.data = acf(path, plot=FALSE, type=type, lag.max=lag.max)$acf[sample]
    acf.data = sapply(acf.data, max, 0)
    acf.data = ifelse(is.na(acf.data), 0, acf.data)
    names(acf.data) = final.names
    acf.data
  }
  
  moments.summary = function(data) {
    data %>%  
    reframe(across(names(.),
                     c(mean, ~sd(.x)^2, skewness, kurtosis), 
                     .names="{.col}_{c('mean', 'sd', 'skew', 'kurt')[.fn]}"))
  }
  
  fcanonical.summary = function(data) {
    data = data %>% dplyr::select(-t)
    moments = moments.summary(data)
    acf = acf.summary(data, dt)
    acf %>% as.matrix() %>% t() %>% cbind(moments) %>% as.matrix()
  }
  
  theta.list = list(
    drift = theta[1],
    diffuse = theta[2])
  
  data = do.call(wiener.sim.EasyABC, theta.list)
  fcanonical.summary(data)
}

prior = list(
  c("unif", 0.5788, 5.0012),
  c("unif", -0.9666, 3.9648)
)

fmodel(c(1,-0.5))

sobs.vec = sobs %>% as.vector()

results = ABC_mcmc("Marjoram",
                   fmodel,
                   prior,
                   sobs.vec,
                   n_rec=10000,
                   n_between_sampling=10,
                   n_calibration = 100,
                   tolerance_quantile = 0.99,
                   use_seed = TRUE,
                   progress_bar = TRUE)


?ABC_mcmc



ABC_mcmc()