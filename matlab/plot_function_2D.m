function plot_function_2D()

plottools

% x = [-1:.1:1] ; 
% y = [-1:.1:1] ;

x = [0:.1:15] ; 
y = [0:.1:15] ;

n = length(x); 
Z = zeros(n,n);

for i = 1:n; 
    for j = 1:n;         
          
        xx = x(i)-10;
        yy = y(j)-10;
        
        Z(i,j) = 10 - (2*(xx^2) + yy^2 + xx*yy);
    
    end;
end;

%***************
% 2D PLOT
%***************

% V = [.001,.002,.005,.01,.02,.05,.10];

[X,Y] = meshgrid(x,y);

[C,h] = contour(X,Y,Z);

set(h,'LineWidth',2);

% colormap white



