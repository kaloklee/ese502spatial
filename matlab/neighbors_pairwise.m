function N12 = neighbors_pairwise(L1,L2,k)

% NEIGHBORS_PAIRWISE computes neighbors for L1 in L2 and outputs the list,
% N12, of first k nearest numbers in L2 for each location in L1.



% Written by: TONY E. SMITH, 4/30/10
%
% INPUTS: L1 = (n1 x 2)-matrix of locations, L1(i,:) = (X1i,Y1i)
%         L2 = (n2 x 2)-matrix of locations, L2(i,:) = (X2i,Y2i)
%
% OUTPUTS: N12 = row numbers of L2-nearest neighbor to L1
%                ( N12(i) = row in L2 of nearest neighbor to i in L1 )
%
%          NOTE: Only the first k points in the distance ordering are
%                used. So there may be neighbors at the same distance that
%                are omitted.

n1 = size(L1,1);
n2 = size(L2,1);  %numbers of locations

if k > n2
    
    error('k cannot be greater than the number of points in L2');
    
end

R2 = [1:n2]';

N12 = zeros(n1,k);

for i = 1:n1
    
    Di = sqrt( (L1(i,1) - L2(:,1)).^2 + (L1(i,2) - L2(:,2)).^2 );
    
    List = [R2,Di];
    
    List = sortrows(List,2);
    
    N12(i,:) = List(1:k,1);
    
end


    
 



