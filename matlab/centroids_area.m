function [C,A] = centroids_areas(bnd)

%CENTROIDS takes a boundary file in standard format (below) and outputs 
%          the centroid coordinates and areas of these polygons . 

%Written by: TONY E. SMITH, December 7, 2013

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


Z = polyform(bnd);

n = size(Z,1);

C = zeros(n,2);

A = zeros(n,1);

for i = 1:n
   
   n1 = Z(i,1);
   
   n2 = Z(i,2);  %(n1,n2) define polygon i
   
   x_num = 0;
   y_num = 0;
   area = 0;
   
   for j = n1:n2-1 %note: bnd(n2,:) = bnd(n1,:)
      
      x1 = bnd(j,1);
      y1 = bnd(j,2);
      x2 = bnd(j+1,1);
      y2 = bnd(j+1,2);
      
%     diff = (x1*y2 - x2*y1);
      diff = (x1*y1 - x1*y2);  %clockwise sign correction
      
      x_num = x_num + diff*(x1 + x2);
      y_num = y_num + diff*(y1 + y2);
      area = area + diff/2;
      
   end
   
   C(i,1) = (1/6)*x_num/area;
   C(i,2) = (1/6)*y_num/area;   
   A(i,1) = area;
   
      
end
