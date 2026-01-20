source("auxiliary.R")
source("abc/abc.mcmc.R")
source("abc/abc.std.R")

require.packages("glue")

load.summary.data = function(
    base.path,
    experiment,
    option,
    summary) {
  
  data.dir = glue("{base.path}/{experiment}/{option}")
  data.files = list.files(data.dir, pattern = glue("summary.[0-9].{summary}.Rdata"), full.names = TRUE)
  
  if (length(data.files) == 0)
    return(NULL)
    
  data = NULL
  
  for (data.file in data.files) {
    object.name = load(data.file)
    data.chunk = eval(parse(text=object.name))
    
    if (is.null(data)) {
      data = data.chunk
    } else {
      data$dftheta = union_all(data$dftheta, data.chunk$dftheta)
      data$dfssim = union_all(data$dfssim, data.chunk$dfssim)
    }
  }
  
  return(list(
    data = data,
    files = data.files))
}

run.abc.filter = function(
    method = c("accept-reject", "mcmc", "smc"),
    dftheta,
    dfssim,
    rproposal,
    rsim,
    dproposal,
    dprior,
    fsummary,
    sobs,
    epsilon,
    kernel,
    distance,
    constraints = NULL) {
  
  method.options = c("accept-reject", "mcmc", "smc")
  
  if (is.null(method))
    stop("Please specify an ABC filtering method.")
  
  for (method.opt in method) {
    
    if (method.opt == "mcmc")
      abc.results = apply.mcmc.filter(
        dfssim = dfssim,
        dftheta = dftheta,
        rproposal = rproposal,
        rsim = rsim,
        dproposal = dproposal,
        dprior = dprior,
        fsummary = fsummary,
        sobs = sobs,
        epsilon = epsilon,
        kernel = kernel,
        distance = distance)
  }
  
  abc.results$epsilon = epsilon
  return(abc.results)
}