function OUT = spher_mat(x,D)

%SPHER = spherical variogram for a MATRIX of values.

%Written by: TONY E. SMITH, 2/24/98

%INPUTS: (i)   x(1) = range
%        (ii)  x(2) = sill
%        (iii) x(3) = nugget
%        (iii) D = (mxm)-matrix of dist values (Dij)
%OUTPUT:
%        OUT = (mxm)-matrix of spherical values for D

m = length(D(:,1)) ;

D = min(D,x(1)*ones(m)) ; %This makes var = sill for d > range

a = max([0,x(3)]) ; %ensures that nug is nonnegative

OUT = (a*ones(m)) + (x(2) - a) *...
          (((3*D)/(2*x(1))) - ((D.^3)/(2*x(1)^3))); 
      
     
   
   
