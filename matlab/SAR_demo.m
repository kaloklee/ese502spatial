%SAR_DEMO

%s = round(100000*rand(1,1))

s = 123456;

rand('seed',s);

%s = rand('state');

n = 20;

x = [1:n]';

%e = 10*normrnd(0,1,n,1);

rho = .9;

v = .5*ones(n-1,1);

W = diag(v,1) + diag(v,-1);

W(1,:) = 2*W(1,:);   %modify end values

W(end,:) = 2*W(end,:);

u = inv(eye(n) - rho*W)*e;

y = 10*ones(n,1) + 2*x + u;

plot(x,y,'.','MarkerSize',12);

hold on;

y0 = 10*ones(n,1) + 2*x;

plot(x,y0);

hold on;

X = [ones(n,1),x];

b = X\y;

yhat = X*b;

plot(x,yhat,'r');

hold on;

[OUT,cov,DAT] = sar(y,x,W,'x');

y1 = OUT(:,1);

plot(x,y1,'k');

