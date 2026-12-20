function plot_function_maximum()

plottools

X = [-10:.5:15]; 
Y = [-10:.5:10];
n = length(X); 
Z = zeros(n,n);

for i = 1:n; 
    for j = 1:n;  
        
        x = X(i) - 2;
        
        y = Y(j) - 4;
             
        Z(i,j) = 1000 - (4*(x^2) + 3*y^2 + x*y);
    
    end;
end;

%***************
% 3D PLOT
%***************

% surfc_ts(Z);

[X0,Y0] = meshgrid(X,Y);

surf(X0,Y0,Z);

colormap white

% axis([-1 1 -1 1  0 9])



