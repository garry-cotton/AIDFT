source("auxiliary.R")
require.packages("runner")
require.packages("dplyr")

path.metrics.schema = matrix(
  data = 1:10,
  nrow = 10, 
  ncol = 1, 
  dimnames = list(NULL, c("trialBin"))) %>% 
  as.data.frame()

combined.path.summarizer = function(data) {
  sdata = data %>% 
    group_by(trialBin, choiceIsHighP) %>% 
    summarize(count = n(), 
              mean_rt = mean(rt, na.rm=T),
              .groups = "drop_last") %>% 
    mutate(mean_acc = count / sum(count)) %>%
    filter(choiceIsHighP == 1, .preserve=T) %>%
    dplyr::select(-c(count, choiceIsHighP))
  
  if (nrow(sdata) < 10)
    sdata = left_join(
      path.metrics.schema,
      sdata,
      by = join_by(trialBin)) %>%
      replace(is.na(.), 0)
  
  sdata
}

acc.path.summarizer = function(data) {
  sdata = data %>% 
    group_by(trialBin, choiceIsHighP) %>% 
    summarize(count = n(), .groups = "drop_last") %>% 
    mutate(mean_acc = count / sum(count)) %>%
    filter(choiceIsHighP == 1, .preserve=T) %>%
    dplyr::select(-c(count, choiceIsHighP))
  
  if (nrow(sdata) < 10)
    sdata = left_join(
      path.metrics.schema,
      sdata,
      by = join_by(trialBin)) %>%
      replace(is.na(.), 0)
  
  sdata
}

rt.path.summarizer = function(data) {
  sdata = data %>% 
    group_by(trialBin, choiceIsHighP) %>% 
    summarize(mean_rt = mean(rt, na.rm=T), .groups = "drop_last") %>%
    filter(choiceIsHighP == 1, .preserve=T) %>%
    dplyr::select(-choiceIsHighP)
  
  if (nrow(sdata) < 10)
    sdata = left_join(
      path.metrics.schema,
      sdata,
      by = join_by(trialBin)) %>%
      replace(is.na(.), 0)
  
  sdata
}

rt.ma.path.summarizer = function(data) {
  data = rt.path.summarizer(data)
  
  if (nrow(data) == 0)
    return(data)
    
  data %>% 
    as.data.frame() %>%
    mutate(ma_mean = runner(
      x = mean_rt,
      k = 3,
      lag = -1,
      mean)) %>%
    dplyr::select(-mean_rt)
}

acv.summary = function(data) {
  sdata = data %>%
    combined.path.summarizer() %>%
    ungroup()
  
  acc.acv = sdata %>%
    dplyr::select(mean_acc) %>%
    acf(plot=F)
  
  rt.acv = sdata %>%
    dplyr::select(mean_rt) %>%
    acf(plot=F)
  
  mean.end.points = sdata %>%
    ungroup() %>%
    filter(trialBin %in% c(1,2,5,6,9,10)) %>%
    mutate(grouping = ceiling(trialBin / 2)) %>%
    dplyr::select(-trialBin) %>%
    group_by(grouping) %>%
    summarize_all(~mean(.))

  sdata = c(acc.acv$acf[2:3] %>% replace(is.nan(.), 1),
    rt.acv$acf[2:3] %>% replace(is.nan(.), 1),
    mean.end.points$mean_acc,
    mean.end.points$mean_rt) %>%
    matrix() %>%
    t() %>%
    as.data.frame()
  
  names(sdata) = c("mean_acc_ac1", 
                   "mean_acc_ac2", 
                   "mean_rt_ac1",
                   "mean_rt_ac2",
                   "mean_acc_start",
                   "mean_acc_mid",
                   "mean_acc_end",
                   "mean_rt_start",
                   "mean_rt_mid",
                   "mean_rt_end")
  
  return(sdata)
}

path.summary = function(data, summarizer) {

  data %>% 
    filter(!is.na(choiceIsHighP)) %>%
    summarizer() %>% 
    ungroup() %>%
    pivot_longer(
      cols = names(select(., -trialBin)),
      names_to = "metric",
      values_to = "value",
      values_drop_na = F) %>%
    unite(metric, c("metric", "trialBin")) %>%
    pivot_wider(
      names_from = "metric",
      values_from = "value")
}
