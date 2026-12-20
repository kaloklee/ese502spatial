function Benzene_fit(loc,xmin,xmax,ymin,ymax,del,poly)

% BENZINE_FIT fits two exponential densities to the benzene 
% concentrations on the site using least squares.

% Assumes benzene_fit.mat in workspace

%Make center points of density concentrations

M1 = loc(27,:);

M2 = loc(146,:);

a1 = .1;

a2 = 1;

w1 = 10;

w2 = 10;

n = size(loc,1);

x = [xmin:del:xmax];

y = [ymin:del:ymax];

m1 = length(x);

m2 = length(y);

[X,Y] = meshgrid(x,y);

D1 = (X - M1(1)*ones(m2,m1)).^2 + (Y - M1(2)*ones(m2,m1)).^2;

D1max = max(max(D1));

D1 = D1/D1max;

Z1 = w1*exp(-D1/a1);

poly_plot(poly);

hold on;

[C,h] = contour(X,Y,D1);

set(h,'LineWidth',2);

colormap cool

colorbar('vert');









