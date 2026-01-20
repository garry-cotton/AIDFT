source("auxiliary.R")
require.packages("expm")

##################################
####### DISTANCE FUNCTIONS #######
##################################

euclidean.distance = function(x) {
  x^2 %>% sum() %>% sqrt()
}

mahalanobis.distance = function(x, sigma.inv) {
  x.mat = x %>% as.matrix()
  
  if (nrow(x.mat) > 1)
    x.mat = t(x.mat)
  
  x.mat %*% sigma.inv %*% t(x.mat) %>% c()
}

get.abc.distance = function(name, differences) {
  if (name == "euclidean") {
    return(euclidean.distance)
  }
  else if (name == "mahalanobis") {
    sigma.inv = mahalanobis.normalizer(differences)
    fmahalanobis = function(x) {
      mahalanobis.distance(x, sigma.inv)
    }

    return(fmahalanobis)
  }
}

mahalanobis.normalizer = function(data) {
  cov(data) %>%
    solve()
}

mad.normalizer = function(data) {
  
}

get.abc.distance.normalizer = function(name) {
  if (name == "euclidean")
    return(dummy.normalizer)
  else if (name == "mahalanobis")
    return(mahalanobis.normalizer)
  else if (name == "mad.euclidean")
    return(mad.euclidean.normalizer)
}