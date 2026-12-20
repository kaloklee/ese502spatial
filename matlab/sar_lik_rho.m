function L = sar_lik_rho(rho,low,high,val,W,y,X) 

%SAR_LIK is the (negative) concentrated B = sparse(eye(n) - rho*W) ;
%likelihood function
%
%INPUTS: (i)   z = vector of parameters
%              z(1) = rho
%        (ii)   W = weight matrix
%        (iii)  e = residual n-vector
%        (iv)   X = (nxkk)data matrix (kk = k+1 includes 1-vector) 
%        
%OUTPUT: L = value of likelihood 

n =  size(X,1) ;

rho = min([rho,high - .00000001]) ;

rho = max([rho,low + .00000001]) ;

B = speye(n) - rho*sparse(W) ;

% b = inv(X'*B'*B*X)*X'*B'*B*y;

b = (B*X)\(B*y) ;

e = y - X * b ;  

LogDet = sum(log(1 - rho*val)) ;

L = (n/2)*log(e'*B'*B*e) - LogDet;


 