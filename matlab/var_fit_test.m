function OUT = var_fit(y,D,G,N,var)

%VAR_FIT = least-squares fit of spherical variogram.

%Written by: TONY E. SMITH, 2/20/98
%
%Functions called: err_fit.m
%
%INPUTS:
%
%  (i)    y = [r,a] = initial values of range and nugget
%  (ii)   D = vector of distance values
%  (iii)  G = vector of empirical variogram values
%  (iv)   N = bin counts
%  (v)  var = sample variance of z-values
%  
%OUTPUTS: 2x1 cell
%         OUT{1} = [r,s,a] = estimated range, sill, and 
%                  nugget values of the spherical variogram.
%         OUT{2} = number of iterations (max = 600)


u = ones(length(D),1) ;

n = sum(N);

[pp,opt] = fmins('err_fit_test',y,[],[],u,D,G,N,n,var);

r = pp(1);

a = pp(2);

theta = min(D,r)/r ;

THETA = N'*theta/n ;

s = (var - (1 - THETA)*a)/THETA;

p = [r,s,a];

%Here opt is the option vector

%Finally, be sure that the nugget is not bigger than the sill.
%(This is Cressie's 'relative sill' approach)

%p(2) = p(3) + abs(p(2) - p(3)) ;


OUT{1} = p ;

OUT{2} = opt(10); %Number of iterations used in FMINS