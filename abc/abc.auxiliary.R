source("auxiliary.R")
source("abc/distances.R")

require.packages("collapse")

normalizer.g = NULL
calibrated.results.g = NULL
theta.g = NULL

# Parse proposal conditions for ABC MCMC
get.operators = function(str) {
  op = str_extract(str, ">")
  
  if (is.na(op))
    op = str_extract(str, "<")
  
  return(op)
}

get.calibrations = function(calibration.data, sobs, distance, tol) {

  dfsdifference = calibration.data$dfssim %r-% sobs
  fdistance = get.abc.distance(distance, dfsdifference)
  
  cat("\rCalibrating ABC threshold.", "\n")
  calibrations = dfsdifference %>%
    mutate(index = row_number(),
           distance = apply(., 1, fdistance)) %>% 
    dplyr::select(index, distance) %>% 
    slice_min(order_by = distance, 
              prop = tol)

  epsilon = calibrations %>% pull(distance) %>% max()
  calibrated.results = calibration.data$dftheta[calibrations$index,]
  calibrated.results.g <<- calibrated.results

  return(
    list(
      calibrated.results = calibrated.results,
      epsilon = epsilon))
}

get.summaries = function(sims, fsummary, show.progress = T) {
  n.sims = length(sims)
  sim = sims[[1]]
  ssim = fsummary(data = sim)
  dfssim = data.frame(matrix(nrow = n.sims, ncol = ncol(ssim)))
  
  if ("matrix" %in% class(ssim)) {
    names(dfssim) = colnames(ssim)
  } else {
    names(dfssim) = names(ssim)
  }

  for (i in 1:n.sims) {
    sim = sims[[i]]
    # Generate summary stats
    ssim = fsummary(data = sim)
    dfssim[i,] = ssim
    
    if (show.progress)
      cat(paste("\r", "Summarizing simulation:", i))    
  }
  
  cat("\n")
  dfssim
}

generate.proposal = function(calibrations, constraints = NULL) {
  
  cat("\rGenerating calibrated proposal distribution.\n")
  calibrated.results = calibrations$calibrated.results
  
  theta.mean = calibrated.results %>%
    summarize_all(~mean(.x))
  theta.sd2 = calibrated.results %>%
    summarize_all(~2*sd(.x))
  
  stats = theta.mean %>%
    rows_append(theta.sd2) %>%
    t() %>%
    as.data.frame() %>%
    mutate(key = rownames(.))
  
  names(stats)[1:2] = c("mean", "sd2")
  
  n.sd = stats %>% filter(!is.na(sd2)) %>% nrow()
  
  if (n.sd == 0)
    stop("Insufficient calibrations to generate a proposal distribution. Consider increasing n.calibrations.")
  
  stats = stats %>%
    mutate(
      min = round(mean - sd2, 4),
      max = round(mean + sd2, 4)) %>%
    dplyr::select(key, min, max)
  
  if (!is.null(constraints)) {
    
    constraints.set = get.tabulated.constraints(constraints)
    constraints.set = constraints.set %>% 
      filter(operator == ">") %>% 
      mutate(min = value) %>% 
      full_join(constraints.set %>% 
                  filter(operator == "<") %>% 
                  mutate(max = value),
                by = join_by(key)) %>%
      dplyr::select(key, min, max) %>%
      mutate(
        min = ifelse(is.na(min), -Inf, min),
        max = ifelse(is.na(max), Inf, max)) %>%
      group_by(key) %>%
      summarize(
        min = paste(unique(min), collapse=","),
        max = paste(unique(max), collapse=","))
    
    stats = stats %>% 
      left_join(constraints.set, by = join_by(key)) %>%
      rowwise() %>%
      mutate(
        min = ifelse(is.na(min.x), as.character(min.y),
                     paste0("max(", min.x, ",", min.y, ")", collapse="")),
        max = ifelse(is.na(max.x), as.character(max.y),
                     paste0("min(", max.x, ",", max.y, ")", collapse=""))) %>%
      dplyr::select(key, min, max) %>%
      ungroup()
  }
  
  rproposal.spec = stats %>%
    mutate(text = paste0(
      key, " = runif(1,", min, ",", max, ")")) %>% 
    summarize(function.text = paste(text, collapse = "; "),
              function.keys = paste(key, "=", key, collapse = ",")) %>% 
    mutate(function.body = paste(
      "rproposal = function() { ", function.text, "; return(list(", function.keys, "))}")) %>%
    pull(function.body)
  
  dproposal.spec = stats %>%
    mutate(text = ifelse(
      min == max, 
      "1", 
      paste0(
        "dunif(", key, ",", min, ",", max, ")"))) %>% 
    summarize(function.text = paste(text, collapse = ", "),
              function.keys = paste0(key, " = x$", key, collapse = "; ")) %>%
    mutate(function.body = paste(
      "dproposal = function(x) { ", function.keys, "; return(prod(", function.text, "))}")) %>%
    pull(function.body)
  
  yay <<- list(
    rproposal = eval(parse(text=rproposal.spec)),
    dproposal = eval(parse(text=dproposal.spec)))
  
  return(list(
    rproposal = eval(parse(text=rproposal.spec)),
    dproposal = eval(parse(text=dproposal.spec))))
}

get.keys = function(str, op) {
  op.idx = str_locate(str, op)[1]
  str_trim(substring(str, 1, op.idx - 1))
}

get.values = function(str, op) {
  op.idx = str_locate(str, op)[1]
  str_trim(substring(str, op.idx + 1))
}

get.tabulated.constraints = function(constraints.set) {

  constraints.set = strsplit(constraints, ",")[[1]] %>% 
    str_trim() %>%
    as.data.frame()
  names(constraints.set) = "constraint"
  
  constraints.set = constraints.set %>% 
    rowwise() %>% 
    mutate(operator = get.operators(constraint)) %>% 
    mutate(key = get.keys(constraint, operator),
           value = get.values(constraint, operator)) %>% 
    ungroup()
  
  n.constraint = nrow(constraints.set)
  i = n.constraint
  circular.check = c()
  
  while (i > 0) {
    active.constraint = constraints.set[i,]
    key = active.constraint$key
    dependent.loc = which(constraints.set$value == key)
    
    if (length(dependent.loc) == 0) {
      i = i - 1
      next
    }

    if (dependent.loc > i) {
      i = i - 1
      next
    }
    
    dependent.key = constraints.set[dependent.loc,]$key
    idx = active.constraint$index
    
    if (idx %in% circular.check)
      stop()
    
    constraints.set = active.constraint %>%
      rows_append(
        constraints.set %>% 
          slice(-i))
    
    append(circular.check, idx)
  }
  
  return(constraints.set)
}