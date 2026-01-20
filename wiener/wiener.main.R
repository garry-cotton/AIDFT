source("auxiliary.R")
require.packages("dplyr", 
                 "tidyr", 
                 "collapse",
                 "stringr",
                 "twilio")

source("abc/abc.mcmc.R")
source("base.distributions.R")
source("simulated.experiments/summary.R")
source("simulated.experiments/wiener/prep/priors.R")
source("simulated.experiments/wiener/prep/simulation.R")
source("simulated.experiments/wiener/prep/tmax.settings.R")

# REMAINING PARAMETERS #
n.output = 25
n.thinning = 10
n.burn.in = 1000
tol = 0.05
kernel = "gaussian"
distance = "mahalanobis"

# Setup text alerts
Sys.setenv(TWILIO_SID = "ACbc41d7754149498b93439d3fc04b2d28")
Sys.setenv(TWILIO_TOKEN = "ed3d3e34d23f62edf68d3c0e81bb4304")
Sys.setenv(to_number = "+447729041406")
Sys.setenv(from_number = "+447480488566")



# PRIORS #




# SIMULATION #
rsim = function(theta) {
  simulate.boundary.wiener(drift = theta$drift,
                           diffuse = theta$diffuse,
                           t.max = t.max,
                           dt = dt)
}

# EXPERIMENTS
t.max = 20
dt = 0.01
drift.exps = c(1,2,5,10)
diffuse.exps = c(1,2,5)
param.exps = expand.grid(
    drift = drift.exps, 
    diffuse = diffuse.exps) %>%
  filter(drift > diffuse)
n.exps = nrow(param.exps)

# REMAINING PARAMETERS #
n.output = 25
n.thinning = 10
n.burn.in = 1000
tol = 0.05
n.calibrations = 2500
kernel = "gaussian"
distance = "mahalanobis"

calibration.sims = get.calibration.sims(
  rprior.joint,
  rsim,
  #n.calibrations)
  100)

test = system.time(print("a"))
save(test, file="test.R")


get.calibration.summaries(calibration.sims$sims, fsummary)

for (i in 1:n.exps) {

  # Simulated "real" dataset
  params = param.exps[i,]
  drift = params$drift
  diffuse = params$diffuse
  real.data = simulate.boundary.wiener(drift, diffuse, t.max, dt = dt)
  n.data = nrow(real.data)
  
  # COMPOUND SUMMARIES #
  
  
  fsummaries = c(
    wasserstein = fwasserstein.summary,
    canonical = fcanonical.summary,
    sufficient = fsufficient.summary
  )

  for (j in 1:length(fsummaries)) {
  
    tryCatch({
      
      fsummary = fsummaries[[j]]
      set.seed(1)
      abc.output = abc.mcmc.sampler(
        rprior = rprior.joint,
        dprior = dprior.joint,
        rsim = rsim,
        fsummary = fsummary,
        observations = real.data,
        tol = tol,
        n.output = n.output,
        n.calibrations = n.calibrations,
        n.thinning = n.thinning,
        n.burn.in = n.burn.in,
        distance = distance,
        n.cores = 2,
        calibration.sims = calibration.sims)
      
      cat("Posterior drift mean:", abc.output$chain$drift %>% mean() %>% round(6), "\n")
      cat("Posterior diffusion mean:", abc.output$chain$diffuse %>% mean() %>% round(6), "\n")
      
      par(mfrow = c(1,2))
      abc.output$chain$drift %>% hist(main = "Drift")
      abc.output$chain$diffuse %>% hist(main = "Diffusion")
      summary.name = names(fsummaries)[j]
      save(abc.output, 
           file = glue("simulated.experiments/wiener/abc.mcmc.{kernel}.{distance}.exp{i}.{summary.name}.Rdata"))
            
      #tw_send_message(to = Sys.getenv("to_number"),from = Sys.getenv("from_number"),body = "Run complete.")
      
    },
    error = function(e) {
    })
    
    system("shutdown -s -f")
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
