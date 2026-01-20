source("auxiliary.R")
require.packages("parallel", "twilio")
numCores = detectCores()
cl = makeCluster(numCores)

Sys.setenv(TWILIO_SID = "ACbc41d7754149498b93439d3fc04b2d28")
Sys.setenv(TWILIO_TOKEN = "ed3d3e34d23f62edf68d3c0e81bb4304")
Sys.setenv(to_number = "+447729041406")
Sys.setenv(from_number = "+447480488566")

clusterEvalQ(cl, {
  source("auxiliary.R")
  
  require.packages("dplyr", 
                   "tidyr", 
                   "collapse",
                   "stringr")
                   
  source("miletic/priors.R")
  source("miletic/get.data.R")
  source("miletic/simulation.R")
  source("miletic/summary.R")
  source("abc/abc.mcmc.R")})

n.output = 1000
pps = dat.arranged %>% distinct(pp) %>% pull()
n.pp = length(pps)
fsummary = acv.summary
options(warn=0)
pp.dat = dat.arranged %>% filter(pp == pps[1])
constraints = "a > 0, alpha > 0, alpha < 1, w_d > 0, w_s > 0, t_0 > 0.025, t_0 < 1, v_0 > 0, v_0 > w_d, v_0 < w_d + 1"

set.seed(1)
calibrations = get.calibration.sims(
  rprior.joint,
  simulate.exp1.process.wald,
  fsummary,
  pp.dat,
  10000) # Try to remove the need for providing observations here.

clusterExport(cl, ls())
clusterEvalQ(cl, rprior.a)
pp.seq = 1:n.pp
n.runs = ceiling(n.pp / numCores)

for (j in 1:n.runs) {
  pp.subseq = pp.seq[(j - 1) * numCores < pp.seq & pp.seq <= j * numCores]  
  
  parSapply(cl, 
            pp.subseq, 
            run.abc.mcmc.miletic,
            rprior = rprior.joint,
            dprior = dprior.joint,
            rsim = simulate.exp1.process.wald,
            fsummary = fsummary,
            data = dat.arranged,
            n.output = n.output,
            n.thinning = 20,
            n.burnin = 1000,
            tol = 0.05, # Require a limit on how small tolerance can be compared with n.calibrations (or calibration dataset size)
            calibrations = calibrations,
            constraints = constraints,
            #method = "rejection",
            kernel = "epanechnikov",
            distance = "mahalanobis")
}


parallel.result = parSapply(cl, 
          pp.subseq, 
          run.abc.mcmc.miletic,
          rprior = rprior.joint,
          dprior = dprior.joint,
          rsim = simulate.exp1.process.wald,
          fsummary = fsummary,
          data = dat.arranged,
          n.output = n.output,
          n.thinning = 20,
          n.burnin = 1000,
          tol = 0.05, # Require a limit on how small tolerance can be compared with n.calibrations (or calibration dataset size)
          calibrations = calibrations,
          constraints = constraints,
          #method = "rejection",
          kernel = "epanechnikov",
          distance = "mahalanobis")


tryCatch(
  {
    for (i in 1:n.pp) {
      if (i %% numCores == 0 || i == n.pp)
        parSapply(cl, 1:16, print)
      
      pp.number = pps[i]
      pp.dat = dat.arranged %>% filter(pp == pp.number)
      cat(paste("Participant:", pp.number, "\n"))
      seed = .Random.seed
      
      .Random.seed <- seed
      
      abc.output = abc.mcmc.sampler(
        rprior = rprior.joint,
        dprior = dprior.joint,
        rsim = simulate.exp1.process.wald,
        fsummary = fsummary,
        observations = pp.dat,
        n.output = n.output,
        n.thinning = 20,
        burn.in = 1000,
        tol = 0.05, # Require a limit on how small tolerance can be compared with n.calibrations (or calibration dataset size)
        calibrations = calibrations,
        constraints = constraints,
        #method = "rejection",
        kernel = "epanechnikov",
        distance = "mahalanobis")
      
      abc.output = abc.output$abc.results %>% mutate(pp = pp.number)
      
      if (i == 1) {
        abc.results = as.data.frame(matrix(nrow = n.pp * n.output, ncol = ncol(abc.output)))
        names(abc.results) = names(abc.output)
      }
      
      k = (i - 1) * n.output + 1
      l = n.output * i
      
      if (nrow(abc.output) > n.output)
        abc.output = abc.output %>% arrange(abc.alpha) %>% head(n = n.output)
      
      abc.results[k:l,] = abc.output
    }
    
    save(abc.results, file="outputs/acv.summary/abc.mcmc.gaussian.mahalanobis.results.Rdata")
    tw_send_message(
      to = Sys.getenv("to_number"),
      from = Sys.getenv("from_number"),
      body = "Run complete.")
    system("shutdown -s -f")
  },
  error = function(e) {
    tw_send_message(
      to = Sys.getenv("to_number"),
      from = Sys.getenv("from_number"),
      body = "Run failed with error.")
    e
  }
)

run.abc.mcmc.miletic = function(i, 
                           data,
                           rprior, 
                           dprior, 
                           rsim, 
                           fsummary,
                           n.output,
                           n.burnin,
                           n.thinning,
                           tol,
                           constraints,
                           kernel,
                           distance,
                           ...) {
  
  pp.dat = data %>% filter(pp == pps[1])
  run.abc.mcmc(i,
               pp.dat,
               rprior, 
               dprior, 
               rsim, 
               fsummary,
               n.output,
               n.burnin,
               n.thinning,
               tol,
               constraints,
               kernel,
               distance,
               ...)
}

run.abc.mcmc = function(i, 
                        data, 
                        rprior, 
                        dprior, 
                        rsim, 
                        fsummary,
                        n.output,
                        n.burnin,
                        n.thinning,
                        tol,
                        constraints,
                        kernel,
                        distance,
                        ...) {
  
  cat(paste("Participant:", pp.number, "\n"))
  
  abc.output = abc.mcmc.sampler(
    rprior = rprior,
    dprior = dprior,
    rsim = rsim,
    fsummary = fsummary,
    observations = data,
    n.output = n.output,
    n.thinning = n.thinning,
    burn.in = n.burnin,
    tol = tol, # Require a limit on how small tolerance can be compared with n.calibrations (or calibration dataset size)
    constraints = constraints,
    #method = "rejection",
    kernel = kernel,
    distance = distance,
    ...)
}

abc.results = parallel.result[1][[1]] %>% mutate(pp = 1) %>% filter (0 == 1)
j = 0

for (i in seq(1, length(parallel.result), by=3)) {
  j = j + 1
  abc.results = abc.results %>% rows_append(
    parallel.result[i][[1]] %>% mutate(pp = pps[j]))
}
