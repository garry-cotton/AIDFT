load("miletic/data_exp1.RData")
excl.pps = dat %>% filter(excl) %>% distinct(pp) %>% pull()
dat.arranged = dat %>% 
  filter(stimulus_set == 4, !(pp %in% excl.pps)) %>%
  mutate(pp = as.integer(levels(pp))[pp]) %>% 
  arrange(pp, TrialNumber) %>%
  group_by(pp) %>%
  mutate(StimulusTrialNumber = 1:52, .after=TrialNumber) %>%
  ungroup()