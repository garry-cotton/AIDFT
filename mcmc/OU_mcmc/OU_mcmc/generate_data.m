function x = generate_data(N,delta,mu,theta,sigma)
% Generate synthetic data.
% Input: 
%        N: a positive integer. The "time horizon", as we assume integer
%           observation time t in {1,2,...,N}. It's the number of total
%            points you would need to simulate in the time interval [0,T]
% SDE: dXt = theta(mu-Xt)dt + sigma dWt
%        delta: time step, ti-ti-1
%        mu: model parameter
%        theta: model parameter
%        sigma: model parameter
% Output: the time series of states x at
%         times {1,2,...,T}

xinit = 0; % assumed deterministic initial condition
x = zeros(1, N);
x(1)=xinit;
for t = 2:N
      % Exact simulation 
        %x(t) = mu + (x(t-1)-mu)*exp(-theta*delta) + sqrt(sigma^2/(2*theta)*(1-exp(-2*theta*delta)))*randn;
        % Using Euler-Maruyama discretization scheme
      x(t) = x(t-1) + theta*(mu-x(t-1))*delta + sigma*sqrt(delta)*randn;
end




