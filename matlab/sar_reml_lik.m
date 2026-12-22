function L = sar_reml_lik(rho,low,high,val,W,e,X)

% SAR_REML_LIK computes the (negative) concentrated likelihood function 
% for the REML approach

%SAR_LIK is the (negative) concentrated likelihood function
%
%INPUTS: (i)   z = vector of parameters
%              z(1) = rho
%        (ii)   W = weight matrix
%        (iii)  e = residual n-vector
%        (iv)   X = (nxk)data matrix (k = q+1 includes 1-vector) 
%        
%OUTPUT: L = value of likelihood 

[n,k] = size(X) ;

rho = min([rho,high - .0001]) ;

rho = max([rho,low + .0001]) ;

B = speye(n) - rho*sparse(W) ;

BB = B'*B;

LogDet1 = sum(log(1 - rho*val)) ; % = log(det(B))

LogDet2 = log(det(X'*(BB)*X));

L = ((n-k)/2)*log(e'*BB*e) - LogDet1 + .5*LogDet2;


 