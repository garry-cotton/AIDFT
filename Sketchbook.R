source("simulations/experiments.R")

calibration.path = get.calibration.path("wiener", "exp1")
load(file = calibration.path)

theta.save.path = get.calibration.path("wiener", "exp1", "theta.csv")
sims.save.path = get.calibration.path("wiener", "exp1", "sims.csv")

write.csv(calibration.sims$dftheta, file=theta.save.path)
write.csv(training.x, file = sims.save.path)
