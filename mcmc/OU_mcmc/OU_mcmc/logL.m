function out = logL(par,x,delta)
% par triplet (mu,theta,sigma)
% x dataset
% delta time step 
   function logn = lognpdf(x,meanx,stdx)
      logn = -0.5*log(2*pi*stdx^2) - 0.5*(x-meanx)^2/(stdx^2);
   end
   mu = par(1);
   theta = par(2);
   sigma = par(3);
   loglik = 0;
   % inefficient but who cares...
   for ii=2:length(x)
       % If using exact simulation
       % meanx = mu + (x(ii-1)-mu)*exp(-theta*delta);
       % stdx = sqrt(sigma^2/(2*theta)*(1-exp(-2*theta*delta)));
       % If using Euler-Maruyama discretisaton scheme
       meanx = x(ii-1) + theta*(mu-x(ii-1))*delta;
       stdx = sigma*sqrt(delta);
       loglik = loglik + lognpdf(x(ii),meanx,stdx);
   end
   out = loglik;
end