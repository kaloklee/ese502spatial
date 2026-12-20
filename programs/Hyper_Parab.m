function Hyper_Parab( )

x = [-1:.05:1];

y = 1.5*x;

n = length(x);

Z = zeros(n);

for i = 1:n
    
    for j = 1:n
         
        Z(i,j) =  x(i)^2 - y(j)^2;
        
    end
        
end


[X,Y] = meshgrid(x,y);

[C,h] = contour(X,Y,Z);

set(h,'LineWidth',2);

% colormap(parula);

colormap(flipud(parula)); % Reverses color order of 'parula"

colorbar('vert');

% colormap(flipud()); % Reverses color order

pause;

surf(x,y,Z);

colormap(flipud(parula)); % Reverses color order of 'parula"

view([110 70]) %view skewness