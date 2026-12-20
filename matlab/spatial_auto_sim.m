function spatial_auto_sim(rho)

%SPATIAL_AUTO_SIM simulutes a simple regression with spatial
%autocorrelation where W is simple rook.

x = [0:19]';

b0 = 1;

b1 = .8;

sig = 8;

n = length(x);

L = [x,zeros(n,1)];

OUT = dist_wts(L,3,3,0);

W = OUT{1};

res = normrnd(0,sig,n,1);

res = inv(eye(n) - rho*W)*res;

y = b0 + b1*x + res;

Ey = b0 + b1*x;

plot(x,y); hold on;

plot(x,y,'.','MarkerSize',15);

plot(x,Ey,'r','LineWidth',2);

%ols regression

X = [ones(n,1),x];

b = inv(X'*X)*X'*y;

yhat = X*b;

plot(x,yhat,'--r','LineWidth',2);





