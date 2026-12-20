%VARIOGRAM_EXTRAPOLATION illustrates range > bandwidth

x = [0:200]';

p = [150,50,10];

v = spher(p,x);

plot(x,v,'r','LineWidth',2); hold on;

plot(0,60,'k.'); hold on;

plot(0,0,'k.'); hold on;

x0 = [0:100]';

y = spher(p,x0);

n = length(x0);

res = 2*normrnd(0,1,n,1);

y0 = y + res;

plot(x0,y0,'.','MarkerSize',12);
