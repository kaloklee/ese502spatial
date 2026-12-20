function [S,Dist,G,C,D,V]= variogram_check(n);

%This program checks positive definiteness for the candidate variogram

%  g(h) = a + (s - a)*(2*(h/r) - (h/r)^2);

%X = rand(4,2);

S =   [0.77119    0.0029965
      0.14928      0.20899
      0.28636      0.22502
      0.18539      0.46077
       0.1961      0.52684
      0.25881      0.61294
      0.99861       0.3044
      0.98117      0.17673];

Dist = full(distance_mat(S));

Dmax = max(max(Dist));

r = Dmax/2;

s = 4;

a = s/2;

G = a + (s - a)*(2*(Dist./r) - (Dist./r).^2);

C = s - G;

C = C + (s-a)*eye(n);

[V,D] = eig(C);

min(diag(D));


