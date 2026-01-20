source("auxiliary.R")
require.packages("dplyr", 
                 "tidyr", 
                 "collapse",
                 "stringr",
                 "twilio")
source("abc/abc.mcmc.R")
source("base.distributions.R")
source("wiener/summary.R")
source("wiener/simulation.R")

# Setup text alerts
Sys.setenv(TWILIO_SID = "ACbc41d7754149498b93439d3fc04b2d28")
Sys.setenv(TWILIO_TOKEN = "ed3d3e34d23f62edf68d3c0e81bb4304")
Sys.setenv(to_number = "+447729041406")
Sys.setenv(from_number = "+447480488566")

# COMPOUND SUMMARIES #
fwasserstein.summary = function(data) {
  data.g = get("data", envir=globalenv())
  
  data.acf = acf.summary(data$x1, dt, 1)
  data.g.acf = acf.summary(data.g$x1, dt, 1)
  
  data.frame(
    path.distance = wasserstein.summary(data$x1, data.g$x1),
    density.distance = wasserstein.density.summary(data$x1, data.g$x1),
    sdensity.distance = wasserstein.sdensity.summary(data.acf, data.g.acf)
  )
}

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

fmoments.summary = function(data) {
  moments = moments.summary(data$x1) %>% 
    t() %>%
    as.data.frame()
  names(moments) = c("mean", "var", "skew", "kurtosis")
  return(moments)
}

facf.summary = function(data) {
  acf = acf.summary(data$x1, dt, 20) %>%
    t() %>%
    as.data.frame()
  names(acf) = paste0("ac", 1:10)
  return(acf)
}

fsufficient.summary = function(data) {
  data.frame(
    q.var = quad.variation(data$x1),
    x.t = data$x1 %>% tail(1)
  )
}

fsummaries = c(
  wasserstein = fwasserstein.summary,
  canonical = fcanonical.summary,
  sufficient = fsufficient.summary
)

# Experiment configurations
t.max = 20
dt = 0.01
drift.exps = c(1,2,5,10)
diffuse.exps = c(1,2,5)
param.exps = expand.grid(
    drift = drift.exps, 
    diffuse = diffuse.exps) %>%
  filter(drift > diffuse)
n.exps = nrow(param.exps)

for (i in 1:n.exps) {

  # Simulated "real" dataset
  params = param.trials[i,]
  drift = params$drift
  diffuse = params$diffuse
  data = simulate.boundary.wiener(drift, diffuse, t.max, dt = dt)
  n.data = nrow(data)
  
  # PRIORS #
  
  # Prior expectations and sds
  drift.prior.mean = lm(x1 ~ t, data = data)$coefficients[2]
  drift.prior.sd = 3
  diffuse.prior.mean = (quad.variation(data$x1) / t.max) %>% sqrt()
  diffuse.prior.sd = 1.5
  x.final = data[n.data,]$x1
  drift.min = 0
  drift.max = 20
  
  # Diffusion prior params
  diffuse.shape = diffuse.prior.mean^2 / diffuse.prior.sd^2
  diffuse.scale = diffuse.prior.sd^2 / diffuse.prior.mean
  
  # Prior functions
  rprior.joint = function() {
    
    list(
      drift = runif(1,
                    drift.min,
                    drift.max),
      diffuse = rgamma(1, 
                       shape = diffuse.shape, 
                       scale = diffuse.scale) # Diffusion term
    ) }
  
  dprior.joint = function(x) { 
    prod(
      dunif(x$drift,
            min = drift.min,
            max = drift.max),
      dgamma(x$diffuse, 
             shape = diffuse.shape, 
             scale = diffuse.scale)
    ) }
  
  # SIMULATION #
  rsim = function(theta) {
    simulate.boundary.wiener(drift = theta$drift,
                             diffuse = theta$diffuse,
                             t.max = t.max,
                             dt = dt)
  }
  
  # REMAINING PARAMETERS #
  n.output = 250
  n.thinning = 1
  n.burn.in = 100
  tol = 0.05
  n.calibrations = 100
  kernel = "gaussian"
  distance = "mahalanobis"
  
  for (fsummary in fsummaries) {
  
    tryCatch({
      
      seed = .Random.seed
      abc.output = abc.mcmc.sampler(
        rprior = rprior.joint,
        dprior = dprior.joint,
        rsim = rsim,
        fsummary = fsummary,
        observations = data,
        tol = tol,
        n.output = n.output,
        n.calibrations = n.calibrations,
        n.thinning = n.thinning,
        n.burn.in = n.burn.in,
        distance = distance)
      
      print(paste("Posterior drift mean:", abc.output$abc.results$drift %>% mean() %>% round(6)))
      print(paste("Posterior diffusion mean:", abc.output$abc.results$diffuse %>% mean() %>% round(6)))
      
      par(mfrow = c(2,1))
      abc.output$abc.results$drift %>% hist(main = "Drift")
      abc.output$abc.results$diffuse %>% hist(main = "Diffusion")
      save(abc.output, file=paste0("wiener/abc.mcmc.gaussian.mahalanobis.exp", i, ".Rdata"))
      #tw_send_message(to = Sys.getenv("to_number"),from = Sys.getenv("from_number"),body = "Run complete.")
      #system("shutdown -s -f")
    },
    error = function(e) {
      tw_send_message(
        to = Sys.getenv("to_number"),
        from = Sys.getenv("from_number"),
        body = paste("Experiment", i, "failed with error."))
      e
    })
  }
}

load(file="wiener/abc.mcmc.gaussian.mahalanobis.exp2.Rdata")

n.sim = 100
drift.posterior = abc.output$abc.results$drift
diffuse.posterior = abc.output$abc.results$diffuse
n.post = length(drift.posterior)
index.sample = sample(1:n.post, size=n.sim, replace=T)

par(mfrow = c(2,1))
plot(data$t, data$x1, type="l", lwd=2)

for (i in 1:n.sim) {
  index = index.sample[i]
  theta = list(
    drift = 5, # drift.posterior[i],
    diffuse = 2) #diffuse.posterior[i])
  sim = rsim(theta)
  lines(sim$t, sim$x1, col = rgb(red=0, green=0, blue=0, alpha=0.15))
}

plot(data$t, data$x1, type="l", lwd=2)
for (i in 1:n.sim) {
  index = index.sample[i]
  theta = list(
    drift = drift.posterior[i],
    diffuse = diffuse.posterior[i])
  sim = rsim(theta)
  lines(sim$t, sim$x1, col = rgb(red=0, green=0, blue=0, alpha=0.15))
}
abline(h = boundary)
