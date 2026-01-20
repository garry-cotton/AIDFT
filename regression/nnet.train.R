source("auxiliary.R")
source("regression/refine.ffnn.setup.R")

require.packages("torch", "glue")
hidden.size = 100

nnet.exists = function(name, base.path, experiment, option, summary) {
  save.path = glue("{base.path}/{experiment}/{option}/{name}.{summary}.ffnn")
  file.exists(save.path)
}

load.nnet = function(name, base.path, experiment, option, summary) {
  save.path = glue("{base.path}/{experiment}/{option}/{name}.{summary}.ffnn")
  
  if (!file.exists(save.path))
    return(NULL)
  
  msg = glue("Loading model from {save.path}")
  cat(msg, "\n")
  model.ensemble = torch_load(save.path)
  model.state = model.ensemble$model.state
  layer.names = names(model.state) %>%
    .[stringr::str_starts(., "layer")]
  last.layer = model.component.names %>% 
    substring(6, 8) %>%
    as.numeric() %>%
    max()
  
  input.size = model.state$layer1.0.weight$shape[2]
  output.size = model.state[[glue("layer{last.layer}.0.bias")]]$shape[1]

  model = RefineFFNN(input.size, hidden.size, output.size)
  model$load_state_dict(model.state)
  model$loss.ts = model.ensemble$loss.ts
  model$best.loss = model.ensemble$best.loss
  model$optim.state = model.ensemble$optim.state
  return(model)
}

train.nnet = function(
    name,
    base.path,
    experiment, 
    option, 
    summary, 
    X, 
    Y, 
    n.epochs,
    lr = 0.001, 
    hidden.size = 100,
    use.cuda = TRUE,
    model = NULL,
    w = NULL,
    prior.domain = NULL) {
  
  names(X) = paste0("X.", names(X))
  X.names = names(X)
  X.tensor = torch_tensor(X %>% as.matrix())
  
  Y.names = names(Y)
  Y.tensor = torch_tensor(Y %>% as.matrix())
  input.size = length(X.names)
  output.size = length(Y.names)
  n = nrow(Y)  
  
  has.weights = !is.null(w)
    
  if (has.weights)  
    w.tensor = torch_tensor(w %>% as.matrix())

  if (is.null(model))
    model = RefineFFNN(input.size, hidden.size, output.size)
  
  model.state = model$state_dict()
  hidden.size <<- model.state$layer1.0.weight$shape[1]
  
  if (cuda_is_available() & use.cuda) {
    model$to(device = "cuda")
    X.tensor = X.tensor$to(device = "cuda")
    Y.tensor = Y.tensor$to(device = "cuda")
    
    if (has.weights)
      w.tensor = w.tensor$to(device = "cuda")
    
    gc()
  }

  optim = optim_adam(model$parameters, lr = lr)
  #optim.state = model$optim.state
  
  #if (!is.null(optim.state))
  #  optim$load_state_dict(optim.state)
  
  if (has.weights) {
    criterion = nn_weighted_sse_loss()
  } else {
    criterion = nn_mse_loss("sum")
  }
  
  loss.value = Inf
  best.loss = Inf
  loss.ts = c()
  save.path = glue("{base.path}/{experiment}/{option}/{name}.{summary}.ffnn")
  save.frequency = as.integer(max(50, n.epochs / 100))
  
  model$train()
  cat(glue("Model checkpoints will be saved to: {save.path}."), "\n")
  
  for (i in 1:n.epochs) {
    message = glue("\rEpoch {i}: Loss: {loss.value};  Best Loss {best.loss}.")
    cat(message)
    Y.hat.tensor = model(X.tensor)
    
    if (has.weights) {
      loss = criterion(Y.hat.tensor, Y.tensor, w.tensor)
    } else {
      loss = criterion(Y.hat.tensor, Y.tensor)
    }
    
    optim$zero_grad()
    loss$backward()
    optim$step()
    loss.value = trunc(round(loss$item() / n, 6) * 10^6) / 10^6
    loss.ts[i] = loss.value
    
    if (loss.value < best.loss)
      best.loss = loss.value
    
    if (i %% save.frequency == 0 || i == n.epochs) {
      model$eval()
      model.dict = list(
        model.state = model$state_dict(),
        optim.state = optim$state_dict(),
        loss.ts = loss.ts,
        best.loss = best.loss)
      torch_save(model.dict, save.path)
      model$train()
    }
  }

  cat("\n")
  rm(X)
  rm(Y)
  rm(model)
  gc()
  load.nnet(name, base.path, experiment, option, summary)
}

nn_weighted_sse_loss = torch::nn_module(
  "Weighted SSE",

  forward = function(inputs, targets, weights) {
    torch_sum(weights * (inputs - targets)^2)  
  }
)

f.inv.compact.logit = function(z, min, max) {
  normalizer = max - min + 1
  adj = min - 0.5
  x = ifelse(z == -Inf, min, ifelse(z == Inf, max, normalizer * exp(z) / (1 + exp(z)) + adj))
  round(x, 10)
}

f.compact.logit = function(x, min, max) {
  normalizer = max - min + 1
  adj = min - 0.5
  x.adj = (x - adj) / normalizer
  z = ifelse(x < min, -Inf, ifelse(x > max, Inf, log(x.adj / (1 - x.adj))))
  round(z, 10)
}

transformer = function(Y, transforms) {
  for (col in names(Y))
    Y = Y %>% 
      mutate(!!col := eval(parse(text=glue("transforms${col}({col})"))))
  return(Y)
}
