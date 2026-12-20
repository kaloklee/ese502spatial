function clark_evans_plot(lam,m)

%CLARK_EVANS simulates sampling distributions of D_bar

%INPUTS: lam = point density
%          m = sample

x = [0:.1:10];

lam = 2;

f = 2*lam*pi*(x.*exp(-2*lam*(x.^2)));

plot(x,f,'r');