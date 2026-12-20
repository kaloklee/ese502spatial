function plot_function_3D()

plottools

x = [-1:.1:1]; 
y = [-1:.1:1];
n = length(x); 
Z = zeros(n,n);

for i = 1:n; 
    for j = 1:n;         
             
        Z(i,j) = 10 - (2*(x(i)^2) + y(j)^2 + x(i)*y(j));
    
    end;
end;

%***************
% 3D PLOT
%***************

surfc_ts(Z);

colormap white

% axis([-1 1 -1 1  0 9])



