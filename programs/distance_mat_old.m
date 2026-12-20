function D = distance_mat(L)

%DISTANCE computes the list of pairwise distances 
%for a given set of locations (loc).

%Written by: TONY E. SMITH, 2/10/98
%
%INPUTS: loc = (nX2)-matrix of locations, loc(i) = (Xi,Yi)
%
%OUTPUTS: OUT = (nXn)-matrix of pairwise distances
                 

n = size(L,1) ;  %number of locations


% Start procedure.

% X = L(:,1) ; %column vector
% 
% Y = L(:,2) ; %column vector
% 
% U = ones(n,1) ; %column vector
% 
% XX = X*U' - U*X' ;
% 
% YY = Y*U' - U*Y' ;
% 
% D = sqrt(XX.^2 + YY.^2) ;

%This is a faster approach:

L = L';

L2 = sum(L.^2,1);

D = sqrt(repmat(L2,n,1) + repmat(L2',1,n) - 2*L'*L);




