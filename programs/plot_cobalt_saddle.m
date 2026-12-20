function plot_cobalt_saddle(L)

plottools

b0 =        -10653;
b1 =       2783.1;
b2 =       599.27;
b3 =       -237.92;
b4 =       -110.32;
b5 =       81.496 ; 
% 
% b0 =       -8439.8;
% b1 =      0.026299*10^(5);
% b2 =  -2.2044*100;
% b3 =  -1.0621*100;
% b4 =   1.2389*100;

Lmin = min(L);
xmin = Lmin(1);
ymin = Lmin(2);

Lmax = max(L);
xmax = Lmax(1);
ymax = Lmax(2);

del_x = (xmax - xmin)/20;

del_y = (ymax - ymin)/20;

X = [xmin:del_x:xmax]; 
Y = [ymin:del_y:ymax];

nx = length(X);

ny = length(Y);

Z = zeros(nx,ny);

for i = 1:nx; 
    
    x = X(i);
    
    for j = 1:ny; 
        
        y = Y(j);
             
        Z(i,j) = b0 + b1*x + b2*y +b3*x*y + b4*(x^2) + b5*(y^2);
    
    end;
end;


%***************
% 2D PLOT

%***************

[X0,Y0] = meshgrid(X,Y); 

[C,h] = contour(Y0,X0,Z); %switch X and Y

set(h,'LineWidth',2);


%***************
% 3D PLOT
%***************
% 
%surfc_ts(X,Y,Z);

% surf(X,Y,Z);
% 
% colormap white

% axis([-1 1 -1 1  0 9])



