

% %% OU sde in the formulation dXt = theta0*(mu0-Xt)dt+sigma0dWt
%% Fix seed for the pseudo-random numbers (for reproducibility)
rng(10)   % use rng('shuffle') to initialize the seed to a different value each time you run this script

%% Particle marginal MCMC ==========================================================
% Set up some parameters


T= 20;               % Largest value in the time interval
delta=0.01;           % time step
N = round(T/delta)+1;   % Length of data record, assumes integer observational times
numMCMC = 100000;       % Number of iterations in the MCMC sampler
burnin = 5000;         % Number of burnin iterations 
plotOn  = 0;           % 0/1 Plot intermediate sample paths? Warning: a 1 will slow things dowen considerably

% Generate data
mu0 = 10;
theta0 = 2;
sigma0 = 5;
x0 = generate_data(N,delta,mu0,theta0,sigma0);


% Hyperparameters for the uniform distribution U(left,right) for parameter
% mu
prior.mu_left = 0;
prior.mu_right = 20;
% Hyperparameters for the uniform distribution U(left,right) for parameter
% theta
prior.theta_left = 0;
prior.theta_right = 2;
% Hyperparameters for the uniform distribution U(left,right) for parameter sigma
prior.sigma_left = 0;
prior.sigma_right = 10;

% Parameter proposal (standard deviations for Gaussian random walk)
prop.sigma_mu = 0.1;
prop.sigma_theta = 0.1;
prop.sigma_sigma = 0.1;

% Initialization for the parameters FAR from true values
muinit = 1;
thetainit = 1;
sigmainit = 1;

% Run the algorithm
fprintf('Running MCMC. Progress: '); tic;
[mu_pm , theta_pm, sigma_pm, acceptancerate] = mymcmc(numMCMC, x0, prior, prop, muinit, thetainit, sigmainit, delta, plotOn, burnin);

%% Plot the results
figure(1);
subplot(3,1,1)
[fc,xc] = ksdensity(mu_pm(burnin+1:end));
plot(xc,fc,'r-'); hold on
tmp=get(gca,'ylim');
plot([mu0 mu0],tmp*2,'k-');
set(gca,'ylim',tmp);
hold off;
title('Empirical PDF of p(mu | y_{1:T}) after burnin')

subplot(3,1,2)
[fq,xq] = ksdensity(theta_pm(burnin+1:end));
plot(xq,fq,'r-'); hold on
tmp=get(gca,'ylim');
plot([theta0 theta0],tmp*2,'k-');
set(gca,'ylim',tmp);
hold off;
title('Empirical PDF of p(theta | y_{1:T}) after burnin')

subplot(3,1,3)
[fr,xr] = ksdensity(sigma_pm(burnin+1:end));
plot(xr,fr,'r-'); hold on
tmp=get(gca,'ylim');
plot([sigma0 sigma0],tmp*2,'k-');
set(gca,'ylim',tmp);
hold off;
title('Empirical PDF of p(sigma | y_{1:T}) after burnin')

figure;
subplot(3,1,1)
plot(mu_pm)
hline(mu0)
titletext = sprintf('Trace plot of p(mu | y_{1:T}), acc. rate %d percent',acceptancerate);
title(titletext)
subplot(3,1,2)
plot(theta_pm)
hline(theta0)
titletext = sprintf('Trace plot of p(theta | y_{1:T}), acc. rate %d percent',acceptancerate);
title(titletext)
subplot(3,1,3)
plot(sigma_pm)
hline(sigma0)
titletext = sprintf('Trace plot of p(sigma | y_{1:T}), acc. rate %d percent',acceptancerate);
title(titletext)



