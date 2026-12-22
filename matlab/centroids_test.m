function C = centroids(poly,poly1,poly2)

%CENTROIDS takes a boundary file in standard format (below) and outputs 
%          the (approximate) centroid coordinates. 

%Written by: TONY E. SMITH, April 21, 2002

% INPUT: X = (n:2) matrix describing boundaries of k polygons in the form:
%
%          [1   n1
%           x11 y11 
%           x12 y12
%           .
%           .
%           x11 y11
%           2   n2
%           x21 x22
%           .
%           .
%           .
%           k   nk
%           xk1 yk1
%           .
%           .
%           xk1 yk1]

%OUTPUTS:  C = (n:2) matrix of centroid coordinates

n = size(poly,1);

A = 0;

for j = 1:n-1
    
      x1 = poly(j,1);
      y1 = poly(j,2);
      x2 = poly(j+1,1);
      y2 = poly(j+1,2);
      
      A = A + (x1*y2 - x2*y1);
      
end

A = A/2;

% Poly 1

n1 = size(poly1,1);

A1 = 0;

for j = 1:n1-1
    
      x1 = poly1(j,1);
      y1 = poly1(j,2);
      x2 = poly1(j+1,1);
      y2 = poly1(j+1,2);
      
      A1 = A1 + (x1*y2 - x2*y1);
      
end

A1 = A1/2;

% Poly 2

n2 = size(poly2,1);

A2 = 0;

for j = 1:n2-1
    
      x1 = poly2(j,1);
      y1 = poly2(j,2);
      x2 = poly2(j+1,1);
      y2 = poly2(j+1,2);
      
      A2 = A2 + (x1*y2 - x2*y1);
      
end

A2 = A2/2;

% Centroids

x1 = poly1(:,1);

x1 = x1(1:3);

x2 = poly2(:,1);

x2 = x2(1:3);


cx = ((sum(x1)/3)*A1 + (sum(x2)/3)*A2)/A;

A = A;


% C = zeros(n:2);
% 
% for i = 1:n
%    
%    n1 = Z(i,1);
%    
%    n2 = Z(i,2);  %(n1,n2) define polygon i
%    
%    x_num = 0;
%    y_num = 0;
%    denom = 0;
%    
%    for j = n1:n2-1 %note: bnd(n2,:) = bnd(n1,:)
%       
%       x1 = bnd(j,1);
%       y1 = bnd(j,2);
%       x2 = bnd(j+1,1);
%       y2 = bnd(j+1,2);
%       
%      diff = (x1*y2 - x2*y1);
%       
%       x_num = x_num + diff*(x1 + x2);
%       y_num = y_num + diff*(y1 + y2);
%       denom = denom + diff/2;
%       
%    end
%    
%    C(i,1) = (1/6)*x_num/denom;
%    C(i,2) = (1/6)*y_num/denom;   
%       
% end
