function plot_ellipse(A)

% plots a 2-dimensional ellipse as an image of unit cirle

theta = [0:.01:2*pi];

x = cos(theta);

y = sin(theta);

plot(x,y);