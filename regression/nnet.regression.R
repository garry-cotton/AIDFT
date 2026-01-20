source("auxiliary.R")
require.packages("dplyr","caret","torch","luz","stringr","glue","collapse")

train.regression.mlp = function(
    mlp,  
    training.x,
    training.y,
    loss.fn,
    save.path,
    weights = NULL,
    epochs = 2500,
    batch.size = 32,
    weight_decay = 0.001,
    lr = 0.001,
    hidden.size = 10,
    show.plot = T) {

  # Training parameters
  cat("Initating MLP.\n")
  n = nrow(training.x)
  n.batches = ceiling(n / batch.size)
  loss.scores = rep(NA, epochs)
  best.loss.score = Inf

  # Initialise training objects
  x.tensor = torch_tensor(training.x %>% as.matrix())
  y.tensor = torch_tensor(training.y %>% as.matrix())

  if (!is.null(weights))
    w.tensor = torch_tensor(weights) %>% torch_reshape(list(n, 1))
  
  optimizer = optim_adam(mlp$parameters, weight_decay = weight_decay, lr = lr)
  criterion = loss.fn()
  mlp$train()
  
  # Begin training
  cat("Training ABC regression MLP:\n")
  for (i in 1:epochs) {
    indexes = torch_randperm(n) + 1L
    x = x.tensor[indexes]
    y = y.tensor[indexes]
    
    if (!is.null(weights))
      w = w.tensor[indexes]
    
    epoch.loss = 0

    for (j in 1:n.batches) {
      batch.indexes = ((j - 1) * batch.size + 1) : min(j * batch.size, n)
      x.batch = x[batch.indexes]
      y.batch = y[batch.indexes]
      
      if (!is.null(weights))
        w.batch = w[batch.indexes]
      
      optimizer$zero_grad()
      y.hat = mlp(x.batch)
      
      if (!is.null(weights))
        loss = criterion(y.hat, y.batch, w.batch)
      else
        loss = criterion(y.hat, y.batch)
      
      epoch.loss = epoch.loss + loss$item()
      loss$backward()
      optimizer$step()
    }
    
    epoch.loss = epoch.loss %>% round(6)
    loss.scores[i] = epoch.loss

    if (epoch.loss < best.loss.score) {
      best.loss.score = epoch.loss
      best.model.number = i
      torch_save(mlp, save.path)
    }
    
    msg = glue("\rEpoch: {i}; Current loss: {epoch.loss}; Best loss: {best.loss.score}")
    cat(msg)
  }
  
  cat("\n")
  best.mlp = torch_load(save.path)
  best.mlp$train(F)
  torch_save(best.mlp, save.path)
  
  return(list(
    loss.scores = loss.scores,
    best.loss = best.loss.score,
    best.model = best.mlp))
}

# Initiate torch NN module

# Loss criteria as per Blum & Francois (2009)
nn_weighted_sse_loss = nn_module(
  "Weighted MSE",
  forward = function(input, target, weight) {
    torch_sum(
      weight * (input - target)^2)
  }
)

nn_weighted_log_sse_loss = nn_module(
  forward = function(input, target, weight) {
    torch_sum(
      weight * (log(target^2) - log(input^2))^2)
  }
)
