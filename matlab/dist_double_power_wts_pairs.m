function A = dist_double_power_wts_pairs(L1,L2,k1,k2,b);

% DIST_POWER_WTS_PAIRS considers two sets of locations, (L1,L2), and first computes 
% distances D = (dij) from each location i in L1 to each location j in L2. It then 
%constructs power weights of the form
% 
% a(dij) = [1 - (dij/b)^k1]^k2 , dij <= b
%        = 0  ,  dij > b
% 
% for any integers k1,k2 > 1, where b > Dmin = bandwidth. 

%Written by: TONY E. SMITH, 5/1/06

%INPUTS: Li = (nix2) coordinate matrices Li=(Xij,Yij),j=1:ni, i =1,2
%        k = integer > 1
%        b = bandwidth  
%            (NOTE: will get error message if b < Dmin)
%
%
%OUTPUTS: A = (n1xn2) weight matrix (in sparse form).                 

n1 = length(L1(:,1)) ;

n2 = length(L2(:,1)) ;

%Compute D

X1 = L1(:,1) ; 

X2 = L2(:,1);

Y1 = L1(:,2) ; 

Y2 = L2(:,2);

U1 = ones(n1,1); 

U2 = ones(n2,1);

XX = X1*U2' - U1*X2' ;

YY = Y1*U2' - U1*Y2' ;

D = sqrt(XX.^2 + YY.^2) ;

d = max(max(D));

d_min = min(min(D));  %calculates min pairwise distance (assumed positive) 

if b < d_min        
    
    error(['bandwidth must be larger than smallest pairwise distance = ',num2str(d_min)]);
    
end

U = ones(n1,n2); %Unit column vector


B = min(U,(D/b).^k1); %truncate all D/b > 1

A = (U - B).^k2; % Here all wij's with dij > b are equal to zero.








