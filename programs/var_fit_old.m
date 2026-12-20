function results = var_fit_old(y,D,G)

%VAR_FIT = least-squares fit of spherical variogram.

%Written by: TONY E. SMITH, 2/20/98
%Modified with Truncation at max(D)/2, 2/23/04
%
%Functions called: err_fit.m
%
%INPUTS:
%
%  (i)   y = [ r0 s0 n0] = initial values of [r s n]
%  (ii)  D = vector of distance values
%  (iii) G = vector of empirical variogram values
%  
%OUTPUTS: results.param = [r,s,a] = estimated range, sill, and 
%                  nugget values of the spherical variogram.
%         results.iter  = number of iterations (max = 600)

u = ones(length(D),1) ;

% [p,opt] = fminsearch('err_fit',y,[],u,D,G);
% 
% p = abs(p) ;

timeo = clock;

[p,err,exitflag,output] = fminsearch('err_fit',y,[],u,D,G);

time_fminsearch = etime(clock,timeo); %check if too long

if exitflag == 0 
    
fprintf(1,'VAR_FIT: convergence not obtained in %3d iterations \n',output.iterations);

end;

results.iter = output.iterations;


%Finally, be sure that the nugget is not bigger than the sill.
%(This is Cressie's 'relative sill' approach)

p(2) = p(3) + abs(p(2) - p(3)) ;

results.param = p ;

results.iter = output.iterations; %Number of iterations used in FMINS