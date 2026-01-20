source("abc/abc.main.R")
source("regression/nnet.train.R")

data.path = "D:/tmp"
abc.path = "abc/results"
experiment = "wiener"
option = "exp1"
summary = "canonical"
nnet.name = "refinement.regressor"

summary.data = load.summary.data(data.path, experiment, option, summary)
#X.1 = summary.data$data$dfssim %>% dplyr::select(drift.1, diffuse.1, cov.sqrt)
#Y.1 = summary.data$data$dftheta %>% dplyr::select(drift.1, diffuse.1, cov.sqrt.1)

X = summary.data$data$dfssim
Y = summary.data$data$dftheta
model = train.nnet(nnet.name, abc.path, experiment, option, summary, X, Y, 2000, hidden.size = 100, lr=0.1)
model = train.nnet(nnet.name, abc.path, experiment, option, summary, X, Y, 2000, model=model, lr=0.01)

Y.hat = model(X %>% as.matrix()) %>% as.matrix() %>% as.data.frame()
names(Y.hat) =  names(Y)


model(summary.data$sobs)


result = torch_load("abc/results/wiener/exp4/refinement.regressor.cnn.ffnn")
test.model = RefineFFNN(5, 100, 5)
test.model$load_state_dict(result$model.state)


result$model.state$layer2.0.bias


summary.data$data$dfssim = Y.hat
