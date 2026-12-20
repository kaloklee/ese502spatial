%grid_perturbed

Xmin = 0;
Xmax = 30;
Xcell = 1;

Ymin = 0;
Ymax = 30;
Ycell = 1;

G = grid_form(Xmin,Xmax,Xcell,Ymin,Ymax,Ycell);

eps = .6*rand(size(G));

G = G + eps;

x = G(:,1);

y = G(:,2);

plot(x,y,'k.')