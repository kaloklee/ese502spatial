function OUT = sar_itr(y,X,W)

%SAR_ITR computes Simultaneous AutoRegression of y on X given 
%        weights W using the (suboptimal)ITERATIVE procedure in 
%        B&G (also in Anselin, p.183).
%
%INPUTS: (i)   y = n-vector of Yi values
%        (ii)  X = (nxk)-matrix of explanatory variables
%                  (Xi1,..,Xik) [NOT including unit vector]
%        (iii) W = (nxn)-matrix of spatial weights
%
%OUTPUTS: OUT = (3x1)-cell array
%         OUT{1} = (k+1)-vector of beta coefficients
%         OUT{2} = rho estimate
%         OUT{3} = Log Likelihood

[n,k] = size(X) ;

%Augment X with unit vector

XX = X ;

clear('X') ;

X(:,1) = ones(n,1) ;

X(:,2:k+1) = XX ;

%Initial OLS estimation of beta

b = X\y ;

e = y - X * b ;

%Initial Estimate of rho

rho = rho_est(W,e) ;

del = 1 ;

while del > .0001
   
   B = sparse(eye(n) - rho * W) ;
   
   A = inv(B' * B) ;
   
   b = lscov(X,y,A) ;
   
   e = y - X * b ;

   rho_new = rho_est(W,e);
   
   del = abs(rho - rho_new) ;
   
   rho = rho_new ;
   
end

%Compute Log Likelihood

var = (1/n) * e'*B'*B*e ;

L = -(n/2)*(1 + log(2*pi) + log(var)) + log(det(B));

OUT{1} = b' ;

OUT{2} = rho ;

OUT{3} = L ;