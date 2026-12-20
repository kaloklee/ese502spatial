function plot_saddle_pt_2D()

plottools

X = [0:.1:10]; 
Y = [0:.1:10];
n = length(X); 
Z = zeros(n,n);

s1 = 1.8;
s2 = 2.1

for i = 1:n; 
    for j = 1:n;  
        
        x = X(i);
        
        y = Y(j);  
               
               
        N1 = exp(-( (x-3)^2 + (y-6)^2 )/s1 );
        
        N2 = exp(-( (x-6)^2 + (y-3)^2 )/s2 );
        
        Z(i,j) = 5 + 4*N1 + 2*N2;       
          
    end;
end;

%***************
% 2D PLOT
%***************

V = [5.4,5.543,5.7,6.2,7.0,8.0];

[X0,Y0] = meshgrid(X,Y);

[C,h] = contour(X0,Y0,Z,V);

set(h,'LineWidth',2);

% clabel(C,h);

C = C;

