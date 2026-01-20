fcanonical.summary = function(data) {
  moments = moments.summary(data$x1) %>% 
    t() %>%
    as.data.frame()
  names(moments) = c("mean", "var", "skew", "kurtosis")
  
  acf = acf.summary(data$x1, dt, 20) %>%
    t() %>%
    as.data.frame()
  names(acf) = paste0("ac", 1:10)
  
  moments %>% bind_cols(acf)
}

fsufficient.summary = function(data) {
  data.frame(
    q.var = quad.variation(data$x1),
    x.t = data$x1 %>% tail(1)
  )
}

# COMPOUND SUMMARIES #
fwasserstein.summary = function(data) {
  
  data.acf = acf.summary(data$x1, dt, 1)
  real.data.acf = acf.summary(real.data$x1, dt, 1)
  
  data.frame(
    path.distance = wasserstein.summary(data$x1, real.data$x1),
    density.distance = wasserstein.density.summary(data$x1, real.data$x1),
    sdensity.distance = wasserstein.sdensity.summary(data.acf, real.data.acf)
  )
}