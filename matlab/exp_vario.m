function v = exp_vario(x,D)

%EXP_VARIO computes values of exponential variogram.

%Written by: TONY E. SMITH, 2/20/98

%INPUTS: (i)   x(1) = range
%        (ii)  x(2) = sill
%        (iii) x(3) = nugget
%        (iii) D = (m,1) vector of dist values (di)
%OUTPUT:
%        v = (m,1) vector of spherical values for D


%Use absolute values to ensure nonnegative inputs

r = abs(x(1)) ; 
s = abs(x(2)) ;
a = max([0 x(3)]) ; 

if s <= a    
    error('sill must be larger than nugget');
end
     
%Compute values

m = length(D) ;

v = (a*ones(m,1)) +  (s - a)*(ones(m,1) - exp(-(3/r)*D));    
   
   
