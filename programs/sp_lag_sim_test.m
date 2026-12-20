function [LAM,LAM0,BETA,V] = sp_lag_sim_test(lam,v,b,X,W,sims);

%SP_LAG_SIM simulates a spatial lag process with
%        all parameters and X,W data given
%        
%INPUTS: (i)     lam = autoregressive parameter
%        (ii)      v = variance
%        (iii)     b = beta vector
%        (iv)      X = (n x k) attribute matrix
%        (v)       W = (n x n) weight matrix
%        (vi)   sims = number of simulations
%        (vii)     E = (optional) Eigenvalues of W
%
%OUTPUT: RHO    = vector of lam estimates
%         V     = vector of variance estimates
%         BETA  = (k+1 x sims) matrix of beta estimates.
%         Ps_R2 = Pseudo R-square (adjusted)
%         R2    = R-square (adjusted)

[n,k] = size(X);

%Augment X with unit vector

X0 = X ;

clear('X') ;

X(:,1) = ones(n,1) ;

X(:,2:k+1) = X0 ;

H = eye(n) - X*inv(X'*X)*X';

HW = H*W;

WHW = W'*H*W;

b0 = b;

%Compute inv(I - lam*W)

B0 = eye(n) - lam*W;

B0inv = inv(B0);

sig = sqrt(v);

%Compute eigenvalues

val = real(eig(full(W)));
      
% [II,JJ,V] = find(val); %find nonzero values
% 
% v0 = min(V);
% 
% v1 = max(V);
%    
% low = max(-1,1/(-abs(v0))) ;
% 
% high = 1/v1 ;

%Simulate data

Z = normrnd(0,1,n,sims) ;

LAM = zeros(sims,1);

LAM0 = zeros(sims,1);

V = zeros(sims,1);

BETA = zeros(k+1,sims);

U = ones(n,1) ;

D = eye(n) - (1/n)*U*U' ; %Deviation Matrix		

%START SIMULATIONS

for i = 1:sims
   
   y = B0inv*(X*b0 + Z(:,i));
   
   [b,lam,v] = sp_lag_silent(y,X,W,val);
   
   LAM(i) = lam;
   
   LAM0(i) = (y'*HW*y)/(y'*WHW*y);
   
   V(i) = v;
   
   BETA(:,i) = b;  
   
   
end

lam = mean(LAM);

lam0 = mean(LAM0);

disp(['lam_mean = ',num2str(lam),'  lam0_mean = ',num2str(lam0)]);

v = mean(V);

disp(['v_mean = ',num2str(v)]);


b = mean(BETA');

disp(['b_mean = ',num2str(b)]);

