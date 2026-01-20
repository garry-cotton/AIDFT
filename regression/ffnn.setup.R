source("auxiliary.R")
require.packages("torch")

SummarizerFFNN = torch::nn_module(
  "SummarizerFFNN",
  initialize = function(input, output_size, variant) {
    
    if (variant == "large") {
      hidden_layers = list(
        layer2 = 250,
        layer3 = 500,
        layer4 = 250,
        layer5 = 125)
    } else {
      hidden_layers = list(
        layer2 = 200,
        layer3 = 150,
        layer4 = 100,
        layer5 = 50)
      }
    
    self$layer1 = nn_sequential(
      nn_linear(input_size, hidden_layers$layer2),
      nn_batch_norm1d(hidden_layers$layer2),
      nn_relu())
    
    self$layer2 = nn_sequential(
      nn_linear(hidden_layers$layer2, hidden_layers$layer3),
      nn_batch_norm1d(hidden_layers$layer3),
      nn_relu())
    
    self$layer3 = nn_sequential(
      nn_linear(hidden_layers$layer3, hidden_layers$layer4),
      nn_batch_norm1d(hidden_layers$layer4),
      nn_relu())
    
    self$layer4 = nn_sequential(
      nn_linear(hidden_layers$layer4, hidden_layers$layer5),
      nn_batch_norm1d(hidden_layers$layer5),
      nn_relu())
    
    self$layer5 = nn_sequential(
      nn_linear(hidden_layers$layer5, output_size))
  },
  
  forward = function(x) {
    x = self$layer1(x)
    x = self$layer2(x)
    x = self$layer3(x)
    x = self$layer4(x)
   self$layer5(x)
  }
)