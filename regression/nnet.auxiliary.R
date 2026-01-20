source("auxiliary.R")
source("regression/cnn.setup.R")
source("regression/ffnn.setup.R")

require.packages("glue", "torch")

get.nnet.summarizer = function(
    nn.type,
    experiment,
    calibration.type,
    force.refresh = FALSE) {
  
  if (exists("active.model") & !force.refresh) {
    if (active.model$experiment == experiment &
        active.model$calibration_type == calibration.type &
        active.model$nn_type == nn.type) {
      return(active.model)
    }
  }
  
  variant = "small"
  #nnet.path = glue("regression/{experiment}.{calibration.type}.summarizer.best.t-False.s-small.{nn.type}.cpu.model")
  nnet.path = glue("regression/{experiment}.{calibration.type}.summarizer.best.t-False.s-small.{nn.type}.model")
  state.dict = torch::load_state_dict(nnet.path)
  
  if (nn.type == "cnn") {
    output.size = state.dict$fc3.bias$shape
    model = SummarizerCNN(output.size, variant, experiment, calibration.type)
    model$load_state_dict(state.dict)
  } else {
    model = SummarizerFFNN()
  }
  
  model$eval()
  active.model <<- model
  return(model)
}

x.as.cnn.tensor = function(mat, split.size = 1) {
  x.tensor = torch_tensor(mat)
  
  if (split.size > 1) {
    x.tensor = x.tensor$split(split.size)
    x.tensor = torch_stack(x.tensor, dim = 1)
  }
  x.tensor = x.tensor$unsqueeze(2)
  return(x.tensor)
}
