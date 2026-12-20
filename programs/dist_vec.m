function D = dist_vec(loc)

% DIST_VEC computes the vector of distinct pairwise distances
%          for a given location vector, loc.

% NOTE: To convert output, D, to a square distance matrix, use
%
%   M = squareform(D);

n = length(loc(:,1)) ; % number of locations

%Compute pairwise distances

D = zeros(n*(n-1)/2, 1) ; %Matrix of pairwise distances

i = 1 ;

k = 1 ;  %counter for DD.

while i < n
   
   j = i + 1 ;
   
   while j <= n
      
      D(k) = sqrt((loc(i,1) - loc(j,1))^2 + ...
         (loc(i,2) - loc(j,2))^2);

      j = j + 1 ;
      
      k = k + 1 ;
      
   end
   
   i = i + 1 ;
   
end
