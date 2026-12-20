function plot_rbf()

x = [0:.001:10];

y1 = exp(-(x - 3).^2);
y2 = exp(-(x - 5).^2);
y3 = exp(-(x - 6.5).^2);

a = .5;

y = a*(2*y1 - 3*y2 + y3);

plot(x,y); hold on;

plot(x,2*y1); hold on;
plot(x,-3*y2); hold on;
plot(x,y3); 
