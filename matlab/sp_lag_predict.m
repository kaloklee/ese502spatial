function y_pred = sp_lag_predict(lam,b,X,X0,W);

%SP_LAG_PREDICT takes the (lam,b) estimates from SP_LAG and computes
%predicted y-values at m sites.

% Written by: T.E.SMITH  7/27/07  

% INPUTS: lam = lambda parameter from sp_lag
%           b = (k+1) column vector of beta estimates from sp_lag
%           X = (n x k) matrix of explanatory variables for sample sites
%          X0 = (m x k) matrix of explanatory variables for prediction sites 
%           W = (n+m x n+m) weight matrix for sample and prediction sites
%               [NOTE: Be sure that the first n rows are for the sample
%               sites.}
%               
%  OUTPUT: y_pred = (m x 1) vector of predicted y-values at the m sites.            
              

[n,k] = size(X); %samples and variables

m = size(X0,1); %number of prediction sites

%check W

N = n + m;

if size(W,1) ~= N
    
    error('W has the wrong dimension. Be sure to include prediction sites.');
    
end

B = eye(N) - lam*W;

XX = [X;X0];

XX = [ones(N,1),XX]; %add intercept

y = inv(B)*XX*b;

y_pred = y(n+1:N);


    
    