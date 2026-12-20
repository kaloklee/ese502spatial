function g_perm_pairwise(x1,x2,W,sims)

% G_PERM compares the global accessibility between two distributions, 
% x1 and x2, with nonnegative values at respective sets of n1 and n2 spatial 
% locations (or areal units). For example, one may consider the accessibility 
% of population, x1, shopping opportunities, x2 (say in square feet of floor space). 
% Significantly high (or low areas of accessibility are measured and tested in terms 
% of G* values, as defined by 
% 
%     G* = (x1'*W*x2)/(x1'*U*U'*x2)
% 
% for ANY nonnegative n1xn2 weight matrix, W, where U is a unit column vector. 

%Written by: TONY E. SMITH, 5/1/06


%INPUTS: (i)       xi = ni-vector of data values for test (i = 1,2)
%        (ii)       W = n1xn2 weight matrix of spatial relations 
%        (iii)   sims = number of simulations to be run
%
%SCREEN OUTPUT:  value and significance level of G*.
%                (example: OUT = .1 implies that there 
%                is only a 10% chance of realizing a 
%                G* value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)


n1 = length(x1);

n2 = length(x2);

U1 = ones(n1,1) ;

U2 = ones(n2,1);

M = zeros(sims,1) ;

%Compute G*(= GG)

GG = (x1'*W*x2)/(x1'*U1*U2'*x2) ;

M0 = GG ;

%Compute test values

for i = 1:sims
   
   %Compute random permutation of locations
   
   P = randperm(n2);
   
   %Compute G* (= GG) by permuting x2

   GG = (x1'*W*x2(P))/(x1'*U1*U2'*x2(P)) ;

   M(i) = GG ;
   
end

%Compute P-values for G*:

I0 = (M == M0);    

I1 = (M > M0);

S = sum(I1) + (.5)*sum(I0); %(.5 for ties)

Pval = (S + 1)/(sims + 1);

%Prepare Screen Output

disp('CLUSTERING RESULTS')
disp(' ');
disp(['G* =',num2str(M0)]);
disp(' ');
disp(['P-Value =',num2str(Pval)]);
