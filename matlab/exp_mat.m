function OUT = exp_mat(x,D)

%SPHER = spherical variogram for a MATRIX of values.

%Written by: TONY E. SMITH, 2/24/98

%INPUTS: (i)   x(1) = range
%        (ii)  x(2) = sill
%        (iii) x(3) = nugget
%        (iii) D = (mxm)-matrix of dist values (Dij)
%OUTPUT:
%        OUT = (mxm)-matrix of spherical values for D

m = size(D,1) ;

r = x(1);

s = x(2);

a = max([0,x(3)]) ; %ensures that nugget is nonnegative

% OUT = (a*ones(m,m)) + (x(2) - a) *...
%           (((3*D)/(2*x(1))) - ((D.^3)/(2*x(1)^3))); 
      
OUT = a*ones(m,m) + (s - a)*(ones(m,m) - exp(-(3/r)*D));     
   
   
