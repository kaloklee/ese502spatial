function p = var_est(M)

%VAR_EST computes the maximum-likelihood estimate of a spherical
%variogram based on data M
%
%INPUTS: M = (Xi,Yi,Vi) = (nx3)-matrix of locations and values
%
%OUTPUT: p = [p(1),p(2),p(3)] = estimated [range,sill,nugget]

S = M(:,1:2) ;

V = M(:,3) ;

n = length(V) ;

D = distance_mat(S) ;

%Initial Estimates

p0 = [3,2,1] ;

%Compute Estimates

p = fmins('var_lik',p0,[1,.001,.001],[],V,D) ; 