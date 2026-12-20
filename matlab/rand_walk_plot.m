function rand_walk_plot(x0,y0,n)

%RAND_WALK_PLOT generates n N(0,1) values (x1,..,xn) and (y1,..,yn) and
%then cumulates (integrates) them to get Granger-Newbold series (X1,..,Xn)
%and (Y1,..,Yn). A regression of Y on X is then run, and the output is
%plotted.

x = normrnd(0,1,n,1);

X = cumsum(x);

y = normrnd(0,1,n,1);

Y = cumsum(y);

X = X + x0; Y = Y + y0;

vnames = strvcat('Y','X');

ols_ts(Y,X,vnames);

plot(x,y,'.'); 

title('X-Y INCREMENTS','FontName','Times','FontSize',14,...
   'FontWeight','bold');

pause;

plot_regr(Y,X,'X-series','Y-series');


