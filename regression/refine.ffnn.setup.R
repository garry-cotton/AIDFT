source("auxiliary.R")
require.packages("torch")

RefineFFNN = torch::nn_module(
  "RefineFFNN",
  initialize = function(input_size, hidden_size, output_size) {

    self$layer1 = nn_sequential(
      nn_linear(input_size, hidden_size),
      nn_batch_norm1d(hidden_size),
      nn_relu())
    
    self$layer2 = nn_sequential(
      nn_linear(hidden_size, hidden_size),
      nn_batch_norm1d(hidden_size),
      nn_relu())
    
    self$layer3 = nn_sequential(
      nn_linear(hidden_size, hidden_size),
      nn_batch_norm1d(hidden_size),
      nn_relu())    
    
    self$layer4 = nn_sequential(
      nn_linear(hidden_size, output_size))
  },
  
  forward = function(x) {
    x = self$layer1(x)
    x = self$layer2(x)
    x = self$layer3(x)
    self$layer4(x)
  }
)
