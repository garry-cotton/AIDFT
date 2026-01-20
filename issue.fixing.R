source("simulations/experiments.R")

experiments = c("wiener", "ou")
kernel.names = c("gaussian", "uniform")
options = paste0("exp", 1:4)
base.path = "D:/tmp"
summaries = c("canonical", "wasserstein", "sufficient", "cnn")
method = "mcmc"

epsilon.quantiles = list(
  gaussian = 0.1,
  uniform = 0.3)

for (experiment in experiments) {
  
  for (i in 1:length(options)) {
    
    for (kernel.name in kernel.names) {
      
      option = options[i]
      calibration.type = ifelse(option == "exp4", "calibration.2d", "calibration.1d")
      fsummaries = get.summary.funcs(experiment, calibration.type, 8, summaries)
      selected.summaries = names(fsummaries)
      n.summaries = length(selected.summaries)
      
      for (j in 1:n.summaries) {
        
        summary = selected.summaries[j]
        summary.data = load.summary.data(base.path, experiment, option, summary)

        if (is.null(summary.data))
          next

        summary.path = summary.data$files[1]
        summary.data = summary.data$data
        dir.name = dirname(summary.path)
        abc.results.path = glue("{dir.name}/abc.{method}.results.{summary}.{kernel.name}.Rdata")
        
        if (!file.exists(abc.results.path))
          next

        object.name = load(abc.results.path)
        abc.results = eval(parse(text=object.name))
        abc.results$sobs = summary.data$sobs
        abc.results$obs = NULL
        save(abc.results, file = abc.results.path)
        
        next
        
        param.names = names(abc.results$abc.results)
        param.prior = get.priors(experiment, option)
        
        if ("cov.sqrt.1" %in% param.names)
          abc.results$abc.results = abc.results$abc.results %>% rename(cov.sqrt = cov.sqrt.1)
        
        if ("theta.diag" %in% param.names)
          abc.results$abc.results = abc.results$abc.results %>% rename(theta = theta.diag)
        
        if ("abc.k" %in% param.names)
          abc.results$abc.results = abc.results$abc.results %>% rename(abc.K = abc.k)
        
        if (FALSE) {
        
        epsilon.quantile = epsilon.quantiles[[kernel.name]]
        epsilon.idx = epsilon.quantile * 20 + 1
        epsilon = summary.data$quantiles[epsilon.idx]
        abc.results$epsilon = epsilon
        fkernel = get.abc.kernel(kernel.name)
        
        if (kernel.name == "gaussian") {
          abc.results$abc.results = abc.results$abc.results %>% 
            mutate(abc.K = fkernel(abc.distance, epsilon))
        } else {
          K = fkernel(abc.results$abc.results$abc.distance[1], epsilon)
          abc.results$abc.results = abc.results$abc.results %>%
            mutate(abc.K = K)
        }

        dfssim = abc.results$abc.results %>% 
          mutate(key = row_number()) %>%
          group_by(across(-c(abc.distance, abc.alpha, abc.K, key))) %>%
          mutate(first.key = min(key)) %>%
          ungroup() %>%
          dplyr::select(-param.names) %>%
          left_join(
            abc.results$dfssim %>%
              mutate(key = row_number()),
            join_by(first.key == key)) %>%
          dplyr::select(-c(key, first.key))
        
        abc.results$dfssim = dfssim
        abc.results$dftheta = NULL
        }
        
        abc.results$param.domain = param.prior$domain
        save(abc.results, file = abc.results.path)
      }
    }
  }
}
