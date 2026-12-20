function [I,z,p] = moran(y,X,W)

%MORAN computes the classical Moran statistic and uses the 
%normal approximation to determine significance.
%
%Written by: TONY E. SMITH, 10/12/2012
%
%INPUTS:  (i)   y = n-vector of yi values
%         (ii)  X = (nxk)-matrix of explanatory variables
%                   (Xi1,..,Xik) [NOT including unit vector]
%         (iii) W = (nxn)-matrix of spatial weights 
%
%               Note: W need NOT be row normalized (but must NOT be
%                    the identity matrix, or degeneracy occurs)
%
%OUTPUTS: (i)   I = Moran's I-value
%         (ii)  z = z-value
%         (iii) P = p-value (for positive correlation)


[n,k] = size(X) ;

%Augment X with unit vector

X0 = X ;

clear('X') ;

u = ones(n,1);

X(:,1) = u ;

X(:,2:k+1) = X0 ;

%Initial OLS estimation of beta

b = X\y ;

r = y - X * b ; %OLS residuals

s = u'*W*u ; %Should be equal to n for row normalized W

I = (n/s)*(r'*W*r)/(r'*r); %Moran's I

%Calculate Moments

M = eye(n) - X*inv(X'*X)*X' ;

%Calculate fast trace [ tr(A*B) = sum(sum(A.*B')) ]

trMW = sum(sum(M.*W'));

mu = (n/s)*trMW/(n-(k+1));

% mu = (n/s)*trace(M*W)/(n-(k+1));

MW = M*W;

trMWMW = sum(sum(MW.*(MW)'));

if sum(sum(abs(W - W'))) == 0 % W is symmetric  

    var = ((n/s)^2)*(( 2*trMWMW + (trMW)^2 )/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
    
else   
    
    MWt = M*W';
    
    trMWMWt = sum(sum(MW.*(MWt)'));
    
    var = ((n/s)^2)*(( trMWMW + trMWMWt + (trMW)^2 )/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
    
end

% var = ((n/s)^2)*((trace(M*W*M*W') + trace(M*W*M*W) + ...
%       ((trace(M*W))^2))/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
   
sig = sqrt(var);

z = (I - mu)/sig ;

p = 1 - normcdf(z);