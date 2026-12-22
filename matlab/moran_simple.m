function [I,z,P] = moran_simple(y,W)

%MORAN_SIMPLE is the special case of MORAN_TEST.m with X = ones(n,1).

%Written by: TONY E. SMITH, 4/09/2011

%INPUTS:  (i)   y = n-vector of yi values

%         (iii) W = (nxn)-matrix of spatial weights (must NOT be
%                    the identity matrix, or degeneracy occurs)


%OUTPUTS: (i)   I = Moran's I-value
%         (ii)  P = p-value (for positive correlation)
%         (iii) r = n:1 vector of OLS residuals

n = length(y);

% Define X

u = ones(n,1);

X = u;

k = 0;

%Initial OLS estimation of beta

b = X\y ;

r = y - X * b ; %OLS residuals

I = (r'*W*r)/(r'*r); %Moran's I

%Calculate Moments

M = eye(n) - X*inv(X'*X)*X' ;

s = u'*W*u ; %Should be equal to n for row normalized W

mu = (n/s)*trace(M*W)/(n-(k+1));

var = ((n/s)^2)*((trace(M*W*M*W') + trace(M*W*M*W) + ...
      ((trace(M*W))^2))/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
   
sig = sqrt(var);

z = (I - mu)/sig ;

P = 1 - normcdf(z);