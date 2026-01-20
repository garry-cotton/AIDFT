options(repos = "http://cran.us.r-project.org")

if (!"remotes" %in% installed.packages()[,1])
  install.packages("remotes")

require.packages = function(...) {
  packages = list(...)
  installed = installed.packages()
  
  for (package in packages) {
    package.ver = NULL
    
    if (length(package) > 1) {
      package.name = package[1]
      package.ver = package[2]
    } else {
      package.name = package
    }
    
    installed.ver = installed[,3][package.name]
    install = !package.name %in% installed[,1]
    upgrade = installed.ver != package.ver
    upgrade = ifelse(is.na(upgrade) || length(upgrade) == 0, FALSE, upgrade)

    if (is.null(package.ver)) {
      if (install)
        install.packages(package.name)
    } else if (upgrade) {
        remotes::install_version(package.name, version = package.ver, upgrade = "always", quiet = TRUE)
    }
    
    require(package.name, character.only = T)
  }
}