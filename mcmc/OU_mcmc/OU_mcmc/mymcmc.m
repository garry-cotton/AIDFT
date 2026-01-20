function [mu,theta,sigma,acceptancerate] = mymcmc(numMCMC, y, prior, prop, muinit, thetainit, sigmainit, delta, plotOn, burnin)
% Runs a pseudo-marginal MCMC algorithm.
%
% The function returns samples from the posterior (c, q, r)<f|y together with the average acceptance rate (percentage).
% Inputs: 
%        - numMCMC: the number of desired MCMC iterations.
%        - y      : the observed data time series
%        - prior  : a structure containing the prior's hyperparameters
%        - prop   : a structure containing the standard deviations for the Gaussian proposal distribution
%        - qinit  : the starting value for the variance parameter q
%        - rinit  : the starting value for the variance parameter r
%        - c0, q0, r0 : the true values of c, q and r (for plotting purposes. Not necessary to conduct inference)
%        - plotOn : if 0 does not plot intermediate sample paths. Warning: a 1 will slow things dowen considerably
%        - burnin : the number of iterations for the burnin phase of MCMC

T = length(y);
mu = zeros(numMCMC,1);
theta = zeros(numMCMC,1);
sigma = zeros(numMCMC,1);
X = zeros(numMCMC,T);
loglik = zeros(numMCMC,1);

% Don't even start if initial parameters are unadmissible
if(thetainit <= 0 || sigmainit <= 0) % Prior probability 0, can't start
     error('Initial parameter values are not admissible.')
end

% Initialize the parameters
mu(1) = muinit;
theta(1) = thetainit;
sigma(1) = sigmainit;

% Initialize the likelihood by running a PF
loglik(1) = logL([muinit,thetainit,sigmainit],y,delta);

if(isnan(loglik(1)) || isinf(loglik(1)))
   error('initial loglikelihood is infinite or NaN.')
end

if(plotOn)
    figure(1);clf(1);
    subplot(311);
    plot([1 numMCMC], mu0*[1 1],'k-'); hold on;
    xlabel('Iteration');
    ylabel('mu');
    subplot(312);
    plot([1 numMCMC],theta0*[1 1],'k-'); hold on;
    xlabel('Iteration');
    ylabel('theta');    
    subplot(313); hold on;
    xlabel('Iteration');
    ylabel('log-likelihood');
end


reverseStr = [];
numaccepted = 0; % initialize the number of accepted proposals

% Run MCMC loop
for(k = 2:numMCMC)
    reverseStr = displayprogress(100*k/numMCMC, reverseStr);
    
    % Propose parameters using Gaussian random walk
    mu_prop = mu(k-1) + prop.sigma_mu*randn(1);
    theta_prop = theta(k-1) + prop.sigma_theta*randn(1);
    sigma_prop = sigma(k-1) + prop.sigma_sigma*randn(1);

    if(theta_prop <= 0 || sigma_prop <= 0 || mu_prop < prior.mu_left || mu_prop > prior.mu_right|| theta_prop < prior.theta_left || theta_prop > prior.theta_right|| sigma_prop < prior.sigma_left || sigma_prop > prior.sigma_right) % must reject
        accept = false;
    else        
        % Run a PF to evaluate the loglikelihood
        loglik_prop = logL([mu_prop,theta_prop,sigma_prop],y,delta);
        logacceptprob = loglik_prop - loglik(k-1); % LogLikelihood contribution
        logacceptprob = logacceptprob; % Prior contribution (no need to introduce the priors of the uniforms, since these cancel out and we took care of the bounds in the IF condition above)
        % accept if u < acceptprob with u~U(0,1)
        accept = log(rand(1)) < logacceptprob;
    end
            
    if(accept)
        mu(k) = mu_prop;
        theta(k) = theta_prop;
        sigma(k) = sigma_prop;
        loglik(k) = loglik_prop;
        if k > burnin  % useful diagnostic: update the number of accepted proposals (after burnin)
            numaccepted = numaccepted+1;
        end
    else
        mu(k) = mu(k-1);
        theta(k) = theta(k-1);
        sigma(k) = sigma(k-1);
        loglik(k) = loglik(k-1);        
    end
    
    % Plot
    if(plotOn)
        if(accept)
            style = 'r.';
        else
            style = 'm.';
        end
        subplot(411);        
        plot(k, mu(k),style);hold on;
        xlim([0 ceil(k/100)*100]);
        subplot(412);
        plot(k, theta(k),style);hold on;
        xlim([0 ceil(k/100)*100]);
        drawnow;
        subplot(413);
        plot(k, sigma(k),style);hold on;
        xlim([0 ceil(k/100)*100]);
        drawnow;
        subplot(414);
        plot(k, loglik(k),style);hold on;
        xlim([0 ceil(k/100)*100]);
        drawnow;          
    end
end

acceptancerate = 100* numaccepted / (numMCMC-burnin-1); % percentage of accepted proposals

end

%-------------------------------------------------------------------
function reverseStr = displayprogress(perc,reverseStr)
msg = sprintf('%3.1f', perc);
fprintf([reverseStr, msg, '%%']);
reverseStr = repmat(sprintf('\b'), 1, length(msg)+1);
end