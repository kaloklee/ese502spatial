function v = spher_zeroed(x,D)

%SPHER computes values of spherical variogram.

%Written by: TONY E. SMITH, 2/20/98

%INPUTS: (i)   x(1) = range
%        (ii)  x(2) = sill
%        (iii) D = (m,1) vector of dist values (di)
%OUTPUT:
%        v = (m,1) vector of spherical values for D


%Use absolute values to ensure nonnegative inputs

r = abs(x(1)) ; 
s = abs(x(2)) ;
a = 0; 

%Initialize values

m = length(D) ;

v = zeros(m,1) ;

D = min(D,r*ones(m,1)) ;

v = (a*ones(m,1)) +  (abs(s - a)) *...
          (((3*D)/(2*r)) - ((D.^3)/(2*r^3))); 
      
     
   
   
