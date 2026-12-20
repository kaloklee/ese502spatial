function V = var_plot(DAT)

%VAR_PLOT uses the output of VAR_SPHER to plot the empirical 
%variogram and spherical fit.
%
%Input: DAT = cell(5,1) = output from var_spher
%
%OUTPUT: plot 

p = DAT{1};

D = DAT{2} ;

G = DAT{3} ;

plot(D,G,'.','MarkerSize',15) ;

hold on ;


%Make fine grid to plot spherical var

Dmax = max(D);

del = Dmax/100;

DD = [del:del:Dmax]';

V = spher(p,DD);

a = p(3);

plot([0;DD],[a;V],'r-','LineWidth',3); hold on;

plot(0,0,'.r','MarkerSize',18); hold on;

gmax = max(G);

g0 = (1.1)*gmax;

ylim([0,g0]); % Expand y-axis

title('VARIOGRAM PLOT','FontName','Arial','FontSize',14,...
   'FontWeight','bold')



