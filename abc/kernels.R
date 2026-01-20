##################################
#######  KERNEL FUNCTIONS  #######
##################################

uniform.kernel = function(distance, tol) {
  distance = abs(distance / tol)
  return (indicator(distance) / 2 / tol)
}

triangular.kernel = function(distance, tol) {
  distance = abs(distance / tol)
  return (indicator(distance) * (1 - distance) / tol)
}

epanechnikov.kernel = function(distance, tol) {
  distance = abs(distance / tol)
  return (indicator(distance) * 3/4 * (1 - distance^2) / tol)
}

biweight.kernel = function(distance, tol) {
  distance = abs(distance / tol)
  return (indicator(distance) * 15 / 16 * (1 - distance^2)^3 / tol)
}

gaussian.kernel = function(distance, tol) {
  distance = abs(distance / tol)
  return (exp(- distance^2 / 2) / sqrt(2) / sqrt(pi) / tol)
}

get.abc.kernel = function(name = "uniform") {
  if (name == "uniform") {
    return(uniform.kernel)
  }
  else if (name == "triangular") {
    return(triangular.kernel)
  }
  else if (name == "epanechnikov") {
    return(epanechnikov.kernel)
  }
  else if (name == "biweight") {
    return(biweight.kernel)
  }
  else if (name == "gaussian") {
    return(gaussian.kernel)
  }
  else {
    stop(paste("The kernel name", name, "provided is not supported. Options are uniform, triangular, epanechnikov, biweight or gaussian"))
  }
}

indicator = function(distance) {
  distance = distance
  
  if (distance > 1)
    return (0)
  
  return (1)
}