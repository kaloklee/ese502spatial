
function [L_v,X_v] = venice_err_krige();


%Form grid locations

     
   Xmin = 496;
   Xmax = 624;
   Xcell = 2;
   Ymin = 351;
   Ymax = 530;
   Ycell = 2;
   
G = grid_form(Xmin,Xmax,Xcell,Ymin,Ymax,Ycell);
   
x = G(:,1) ;
y = G(:,2) ;

%Industry-centered coordinates

x1 = .01*(.873*(x - 418) - .488*(y - 458));
y1 = .01*(.488*(x - 418) + .873*(y - 458));

%Approximation of Elevation Effects

X(:,1) = 10*exp(-x1);

%Industry draw-down function

X(:,2) = exp(-((1.5)*(x1.^2) + (y1.^2)));

%Venice Island draw-down function

x2 = (x - 560) ;
y2 = (y - 390) ;

z2 = sqrt(x2.^2 + y2.^2) ;

X(:,3) = exp(-((z2/35).^8));



%GRID DATA

X_v = X ;
L_v = G ;



