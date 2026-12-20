function spline_plot();

x = [1:5];

y = [.2 .95 .5 .7 .3];

cs = spline(x,[0 y 0]);

x1 = x(1); x2 = x(end);

xx = linspace(x1,x2,101);

plot(x,y,'o',xx,ppval(cs,xx),'-');