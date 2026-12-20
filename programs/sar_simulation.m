function Y = sar_simulation(rho,v,b,X,W,sims,Eig)

%SAR_SIM simulates an autoregressive process given 
%        beta, X, W, and sig = 1.
%
%INPUTS: (i)     rho  = autoregressive parameter
%        (ii)    v  = variance of errors
%        (iii)   b    = (k+1) beta vector
%        (iv)    X    = (n x k) data matrix
%        (v)     W    = (n x n) weight matrix   
%        (vi)   sims  = number of simulated data sets
%        (vii)   Eig  = (optional) eigenvalues of W 
%
%OUTPUT: Y = (n x sims)-matrix of simulated data sets.


%Augment X with unit vector

[n,k] = size(X);

XX(:,1) = ones(n,1) ;

XX(:,2:k+1) = X ;

%Preliminary Computations 

B = inv(eye(n) - rho*W);

mu = XX*b;

sig = sqrt(v);

A = chol(B*B')';

Y = zeros(n,sims);

% RHO = zeros(sims,1);
% 
% V = zeros(sims,1);
% 
% BETA = zeros(k+1,sims);

%Simulate data

for i = 1:sims
   
   z = normrnd(0,1,n,1) ;
   
   y = mu + sig*A*z;   
    
   Y(:,i) = y;     
   
      
end



