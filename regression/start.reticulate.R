source("auxiliary.R")
require.packages("remotes")

cat("Loading reticulate", "\n")
if (!"reticulate" %in% installed.packages()) {
  remotes::install_github("rstudio/reticulate")
  options(reticulate.useImportHook = FALSE)
}

library(reticulate)

conda.list = conda_list()

if (length(conda.list) == 0)
  install_miniconda()

conda_install(packages=c("pytorch", "torchvision", "torchaudio", "cudatoolkit=11.7"))


