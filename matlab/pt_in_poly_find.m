function L0 = pt_in_poly_find(poly,L)

% for a given polygon, poly, this program finds the points of L in poly and
% output an indictor with L0(i) = 1 iff point i is in poly.

n = size(L,1);

L0 = zeros(n,1);

for i = 1:n
    
    x = L(i,:);
    
    L0(i) = pt_in_poly(x,poly);
    
end
    
    