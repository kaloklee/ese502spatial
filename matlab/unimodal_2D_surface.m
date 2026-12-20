function [X,Y,Z] = unimodal_2D_surface(B,b,k1,k2);

% This function creates a unimodal 2D surface.

x = [-B:B/20:0];
x = union(x,-x);
y = x;

[X,Y] = meshgrid(x,y);

n = length(x);

% Make Distances

D = zeros(n,n);

for i = 1:n
    
    for j = 1:n
        
        D(i,j) = norm([x(i),y(j)]);
        
    end
    
end

% Compute Surface

Z = unimodal_kernel_surface(D,b,k1,k2);

% Plot Surface

surf(x,y,Z);

view([110 70]) %view skewness

pause;

plot(X(21,:),Z(21,:),'k','LineWidth',2);

% pause;
% 
% [C,h] = contour(X,Y,Z);
% 
% set(h,'LineWidth',2);
% 
% % colormap cool
% 
% colorbar('vert');
% 

