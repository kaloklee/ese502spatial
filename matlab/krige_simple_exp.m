function OUT = krige_simple_exp(h,p,M,S)

%KRIGE_SIMPLE_EXP computes simple kriging estimates for the exponential
%variogram using sample mean of V-values
%
%The Variogram Parameters are INPUTS.
%
%Written by: TONY E. SMITH, 3/2/06
%
%INPUTS: (i)   h = bandwidth for krige estimate
%
%                NOTE: If there are less than 3 points within distance, h,
%                of a given point, then the three closest points are used.
%
%        (ii)  p = variogram parameters [range,sill,nug]
%        (iii) M = (nx3)-matrix of locations with values:
%                  (Xi,Yi,Vi), i = 1:n
%        (iv)  S = (Nx2)-matrix of locations (Xi,Yi) to be kriged.
%
%OUTPUT: OUT = (Nx2)-vector of kriged values, Ki, and standard
%               errors, SEi, at location (Xi,Yi)

%Compute Covariogram

n = length(M(:,1)) ;

U = ones(n,1) ;

V = M(:,3) ; % values to krige

r = p(1);
s = p(2);
a = p(3);

%computation of covariance

D = distance_mat(M(:,1:2)) ;

C = s*U*U' - exp_mat(p,D)+ (a*eye(n)) ;

clear('D');

mu = mean(V) ; % sample mean ;


%Compute Kriged Values

N = length(S(:,1)) ;

OUT = zeros(N,2) ;

for i = 1:N
   
   %Identify points within distance h of location i
   
   X = S(i,1)* U - M(:,1) ;
   
   Y = S(i,2)* U - M(:,2) ;
   
   DD = sqrt(X.^2 + Y.^2) ;
   
   pos = max(zeros(n,1),(h*U - DD)) ; 
   
   L = find(pos) ;  %List of nonzero positions in DD
   
   m = length(L);
   
   if m < 3    %Extend L to the three closest points in M
      
      list = [[1:n]',DD];
      
      list = sortrows(list,2);
      
      L = list(2:4,1); %choose the 3 pts closest to i      
            
   end
   
   %Compute local covariances
   
   CC = inv(C(L,L)) ; %inverse of local cov matrix
   
   d = DD(L) ; %vector of distances to i
   
   c = p(2)*U(L) - spher(p,d); %local cov vector
   
   %Correct c at any zero-distance points
   
   LL = length(L) ;
   
   for j = 1:LL
      
      if d(j) == 0 
         
         c(j) = c(j) + p(3) ;
         
      end
      
   end
   
   %Now simply set
   
   mu = mean(V);
   
   OUT(i,1) = mu + c' * CC * (V(L) - mu*U(L)) ;
   
   OUT(i,2) = sqrt( p(2) - c' * CC * c );  
   
   
end
