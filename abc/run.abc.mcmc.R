source("auxiliary.R")
source("abc/abc.main.R")
source("abc/abc.auxiliary.R")
source("simulations/experiments.R")
#source("regression/nnet.adjustment.R")

require.packages("glue", 
                 c("dplyr", "1.1.3"), 
                 "functional", 
                 "fs", 
                 "stringr", 
                 "optparse")

refresh = FALSE
experiment = "wiener"
option = "exp1"
summaries = c("moments", 
              "canonical", 
              "wasserstein", 
              "sufficient", 
              "ffnn",
              "cnn", 
              "canonical.pls")
n.adj.reg.epochs = 2500
n.burn.in = 5000
n.thinning = 10
method = "mcmc"
data.path = "D:/tmp"
abc.path = "abc/results"
iter = 1

# Command line handling
option_list = list(
  make_option(c("-e", "--experiment"), type="character", metavar="wiener",
              help = "Experiment setting. Available options are: wiener, ou, leaky or militec. 
              
              Use * for all experiments."),
  
  make_option(c("-o", "--option"), type="character", default="*", metavar="calibration.1d",
              help="Experiment option to run ABC for. Available options are:
                wiener: exp1 through to exp4.
                ou: exp1 through to exp5.
                leaky: exp.
                miletic: pp9.
              
              Use * to select all."),

  make_option("--ncore", type="integer", default=8, metavar = "8",
              help="Number of processor cores to parallelize across."),

  make_option("--data-path", type="character", default="./simulations",
              help="Supply the path where simulations are located."),
  
  make_option("--abc-path", type="character", default="./abc/results",
              help="Supply the path where abc outputs should be saved."),  
  
  make_option("--refresh", action="store_true", default=FALSE, metavar = "FALSE",
              help = "Non-calibration tasks only: refreshes all summaries and proposals for given option.
              Requires relating all calibration data."),
  
  make_option("--test", action="store_true", default=FALSE, metavar = "FALSE",
              help = "Saves a smaller test sample output.
              For non-calibration tasks, also uses a smaller testing calibration set for the experiment data.")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (!is.null(opt$experiment))
  experiment = opt$experiment

options = str_split(opt$option, pattern=",")[[1]]
n.cores = opt$ncore
data.path = opt$`data-path`
abc.path = opt$`abc-path`
refresh = opt$refresh

if (any(options == "*"))
  options = switch(experiment,
                   wiener = paste0("exp", 1:4),
                   ou = paste0("exp", 1:5),
                   leaky = "exp",
                   miletic = "pp9")

current.metrics.files = list.files(
  abc.path, 
  pattern=glue("{experiment}.metrics.iter[0-9]*.Rdata"))

iters = str_replace(current.metrics.files, glue("{experiment}.metrics.iter"), "") %>% 
  str_replace(".Rdata", "") %>% 
  as.integer()

if (length(iters) > 0)
  iter = iters %>% max() %>% + as.integer(refresh)

metrics.path = glue("{abc.path}/{experiment}.metrics.iter{iter}.Rdata")

epsilon.quantiles = list(
  gaussian = 0.1,
  uniform = 0.3)

experiment.metrics = list()
kernel.names = names(epsilon.quantiles)
n.summaries = length(summaries)

for (i in 1:length(options)) {
  
  option = options[i]
  calibration.type = switch(option,
                            exp = "calibration",
                            exp4 = "calibration.2d",
                            exp5 = "calibration.2d.b",
                            "calibration.1d")
  
  data.dir = glue("{data.path}/{experiment}/{option}")
  abc.dir = glue("{abc.path}/{experiment}/{option}")
  
  for (kernel.name in kernel.names) {
    
    selected.summaries = c()
    j = 0
    
    for (summary in summaries) {
      abc.ensemble.path = glue("{abc.dir}/abc.{method}.ensemble.{summary}.{kernel.name}.Rdata")
      abc.params.path = glue("{abc.dir}/iter{iter}/abc.{method}.results.{summary}.{kernel.name}.Rdata")
      abc.adjusted.path = glue("{abc.dir}/iter{iter}/abc.adjusted.{method}.results.{summary}.{kernel.name}.Rdata")
      sim.pair = get.simulator(experiment, option)
      rsim = sim.pair$simulator
      theta.true = sim.pair$theta
      
      skip.thinning = file.exists(abc.params.path)
      skip.abc.filtering = file.exists(abc.ensemble.path)
      
      if (skip.thinning) {
        object.name = load(abc.params.path)
        abc.params = eval(parse(text=object.name))
      } else if (skip.abc.filtering) {
        cat("Loading ABC", method, "ensemble from", abc.ensemble.path, "\n")
        object.name = load(abc.ensemble.path)
        abc.ensemble = eval(parse(text=object.name))
      } else {
        summary.data = load.summary.data(data.path, experiment, option, summary)
      
        if (is.null(summary.data))
          next
        
        summary.path = summary.data$files[1]
        summary.data = summary.data$data
        prior.ensemble = get.priors(experiment, option)
        dprior = prior.ensemble$dprior
        prior.domain = prior.ensemble$domain
        dfssim = summary.data$dfssim
        dftheta = summary.data$dftheta
        rproposal = summary.data$rproposal
        dproposal = summary.data$dproposal
        obs = summary.data$obs
        sobs = summary.data$sobs
        fsummaries = get.summary.funcs(
          experiment = experiment,
          calibration.type = calibration.type,
          obs = obs,
          n.cores = n.cores, 
          summaries = summaries)
        fsummary = fsummaries[[summary]]
        
        distance.name = summary.data$distance.name
        epsilon.quantile = epsilon.quantiles[[kernel.name]]
        epsilon.idx = epsilon.quantile * 20 + 1
        epsilon = summary.data$quantiles[epsilon.idx]
        
        cat(glue("Running ABC {method} for {experiment}.{option}.{summary}.{kernel.name}"), "\n")
        abc.ensemble = run.abc.filter(
          method,
          dftheta = dftheta,
          dfssim = dfssim,
          rproposal = rproposal,
          rsim = rsim,
          dproposal = dproposal,
          dprior = dprior,
          fsummary = fsummary,
          sobs = sobs,
          epsilon = epsilon,
          kernel = kernel.name,
          distance = distance.name)
        
        abccat("Saving ABC", method, "ensemble to", abc.ensemble.path, "\n")
        save(abc.ensemble, file=abc.ensemble.path)
      }
      
      selected.summaries = append(selected.summaries, summary)
      n.param = length(theta.true)
      j = j + 1
      
      if (j == 1) {
        unadj.results = matrix(
          nrow = 1, ncol = n.param) %>%
          as.data.frame()
        names(unadj.results) = names(theta.true)
        adj.results = unadj.results
        unadj.results[1,] = theta.true
        adj.results[1,] = theta.true
        new.matrix = FALSE
      }
      
      ## PERFORM THINNING ##
      if (!skip.thinning) {
        
        abc.params.dir = dirname(abc.params.path)
        
        if (!dir_exists(abc.params.dir))
          dir_create(abc.params.dir)
        
        sobs = abc.ensemble$sobs
        prior.domain = abc.ensemble$param.domain

        abc.predictors = abc.ensemble$dfssim %>%
          .[(n.burn.in + 1):nrow(.),] %>%
          get.thinned.chain(., n.thinning)
        
        thinned.results = abc.ensemble$abc.results %>% 
          .[(n.burn.in + 1):nrow(.),] %>%
          get.thinned.chain(., n.thinning)
        
        abc.params = thinned.results %>%
          dplyr::select(-c(abc.distance, abc.alpha, abc.K))
        
        cat("Saving ABC", method, "outputs to", abc.params.path, "\n")
        save(abc.params, file=abc.params.path)
      }

      ## CALCULATE METRICS ##
      theta.mean = abc.params %>%
        summarize_all(~mean(.x)) %>%
        round(4)
      theta.median = abc.params %>%
        summarize_all(~median(.x)) %>%
        round(4)
      theta.sd = abc.params %>%
        summarize_all(~sd(.x)) %>%
        round(4)
      theta.iqr = abc.params %>%
        summarize_all(~IQR(.x)) %>%
        round(4)
      theta.set.1 = rbind(theta.mean, theta.sd)
      theta.set.2 = rbind(theta.median, theta.iqr)
      theta.stats = paste(
        apply(theta.set.1, 2, paste, collapse=",") %>% paste0("(", ., ")"),
        apply(theta.set.2, 2, paste, collapse=",") %>% paste0("(", ., ")"),
        sep = "/")
      
      unadj.results[j+1,] = theta.stats
    }
    
    rownames(unadj.results) = c("ground truth", selected.summaries)
    experiment.metrics[[option]][[kernel.name]] = unadj.results
  }
  
  save(experiment.metrics, file=metrics.path)
}

cat("Experiment metrics saved to", metrics.path)
