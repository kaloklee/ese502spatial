function rho = rho_est(low,high,val,W,e)

%RHO_EST estimates rho by maximizing logL with direct search
%
%INPUT: (i)   W = weight matrix
%       (ii)  e = estimated error vector
%
%OUTPUTS: rho = estimated value

n = length(W) ;

u = ones(n,1) ;
  
rho = fmin('con_lik',low,high,[],val,W,e) ;
   


