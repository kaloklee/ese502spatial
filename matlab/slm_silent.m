function z = slm_silent(y,X,W,val)

%SLM computes the Spatial Lag Model of y on X given lag weights
%    matrix,W (and using the multivariate FMINS procedure in MATLAB).
%
%Written by: TONY E. SMITH, 4/11/98 (Modified 1/13/2014)
%
%INPUTS: (i)   y = n-vector of Yi values
%        (ii)  X = (nxk)-matrix of explanatory variables
%                  (Xi1,..,Xik) [NOT including unit vector]
%        (iii) W = (nxn)-matrix of spatial weights
%        (iv)  vnames = (optional) names of variables in X. If the variables 
%              are say "altitude" and "temperature", then set:
%              vnames = strvcat('altitude','temperature');For the 
%              case of a single variable, say "altitude", just 
%              write 'altitude'.
%        (v)   val (optional) = vector of eigenvalues of W.
%              [NOTE: for large W-matrices it pays to compute
%               eigenvalues ONCE and then use these as inputs]
%
%OUTPUT: OUT = nX8 matrix with columns:
%        OUT(:,1) = OLS residual vector, r0 .
%        OUT(:,2) = Weighted residuals, W*r0 .
%        OUT(:,3) = SL residual vector, r .
%        OUT(:,4) = Weighted residuals, W*r .
%        OUT(:,5) = y vector .
%        OUT(:,6) = yHat vector .
%        OUT(:,7) = Moran's I value
%        OUT(;,8) = P-value for Moran (normal approx)
%
%               I = Inverse of asymptotic cov matrix
%
%        NOTE: The residual vector, r, is for the reduced
%              OLS model, B*y = X*b + e. Hence, a comparison
%              of the regressions, (r0 on W*r0) and (r on W*r),
%              indicates the degree to which the SL model has
%              reduced (W-type) spatial autocorrelation.
%

%dstop if error

[n,k] = size(X) ;

%Augment X with unit vector

X = [ones(n,1),X] ;

%Initial OLS estimation of beta

b = X\y ;

r0 = y - X * b ;

var0 = (1/n)*r0'*r0 ; %OLS error variance

%Eigen values

if nargin == 5
   
   high = 1/max(val); 
    
   low = - high;
   
elseif nargin < 5
   
   val = eig(full(W));

   high = 1/max(val); 
    
   low = - high;

end


%Initial Estimate of rho

invXX = inv(X'*X);

M = eye(n) - X*invXX*X' ;

e0 = M*y ;

e1 = M*(W*y) ;

z = fminbnd('slm_lik',low,high,[],val,e0,e1,n) ; 

%Compute Log Likelihood

rho = min([z ,high - .001]) ;

rho = max([rho,low + .001]) ;

W = sparse(W);

B = speye(n) - rho*W;

invB = inv(B);

b = invXX*X'*B*y ;

e = B*y - X*b ;

var = (1/n) * e'*e ;

LogDet = sum(log(1 - rho*val)) ;

L = -(n/2)*(1 + log(2*pi) + log(var)) + LogDet ;

LR = n * (log(var0) - log(var)) + 2 * LogDet ;

%Calculate Asymptotic Covariance Matrix for parameter
%vector (b,var,rho)

G = W*invB ;

I(1:k+1,1:k+1) = var*X'*X ;

I(1:k+1,k+2) = zeros(k+1,1) ;

I(1:k+1,k+3) = var*X'*G*X*b ;

I(k+2,1:k+1) = I(1:k+1,k+2)' ;

I(k+2,k+2) = n/2 ;

I(k+2,k+3) = var*trace(G) ; 

I(k+3,1:k+1) = I(1:k+1,k+3)' ;

I(k+3,k+2) = I(k+2,k+3) ;

I(k+3,k+3) = (var^2)*trace(G*(G + G')) + var*(G*X*b)'*(G*X*b) ;

cov = (var^2)*inv(I) ;

se = sqrt(diag(cov)) ;



%SCREEN OUTPUT

info.fmt = '%12.6f'; %print format

%Make Coefficient Display

z_beta = b./se(1:k+1);
z_rho = rho/se(k+3);

z = [z_beta;z_rho];




