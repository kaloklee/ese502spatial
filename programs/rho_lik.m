function NL = rho_lik(rho,y,X,W)

%RHO_LIK computes Negative (Concentrated) Likelihood for values
%        of rho given data y and X with weight matrix W.
%
%INPUTS: (i)   rho 
%        (ii)  y = n-vector of Yi values
%        (iii) X = (nx(k+1))-matrix of explanatory variables
%                  (Xi0,Xi1..,Xik) [including unit vector]
%        (iv)  W = (nxn)-matrix of spatial weights
%
%OUTPUTS: NL = Negative (Concentrated) Likelihood

[n,k] = size(X) ;

%Augment X with unit vector

B = sparse(eye(n) - rho * W) ;

d = det(B) ;

A = inv(B'* B) ;
   
b = lscov(X,y,A) ;

e = y - X * b ;


%Compute Negative (concentrated) Likelihood

var = (1/n) * e'*B'*B*e ;

NL = (n/2)*(1 + log(2*pi) + log(var)) - log(det(B));

