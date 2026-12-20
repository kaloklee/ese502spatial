function plot_function_2D_constrained()

plottools

X = [0:.1:2]; 
Y = [0:.1:2.5];
n1 = length(X);
n2 = length(Y);
Z = zeros(n1,n2);

for i = 1:n1;
    
    x = X(i);
    
    for j = 1:n2;  
        
        y = Y(j);
             
        Z(i,j) = 20 + x + 2*y +25*(x^2) + 15*(y^2) + 2*x*y;
    
    end;
end;

%***************
% 2D PLOT
%***************

V = [30,50,75,115,160,205];

[Y0,X0] = meshgrid(Y,X);

[C,h] = contour(Y0,X0,Z,V);

set(h,'LineWidth',2);

set(gca,'DataAspectRatio',[1 1 1]);

% colormap white





