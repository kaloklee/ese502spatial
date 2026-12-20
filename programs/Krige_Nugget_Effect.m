%SCRIPT for Krige Nugget Effect

% Make data along strip for Eng_Temp81

x = [415:.05:445]';
n = length(x);
y = 380*ones(n,1);
LL1 = [x,y];
XX1 = [x,y,x.^2];

%Now do regular krige along strip and plot results

OUT = u_krige(y0,X0,L0,XX1,LL1,50);
pred = OUT{3};
plot(x,pred,'r.','MarkerSize',15); axis([415,445,15.2,16.2]);

pause;

%Finally, do zeroed version to get smoothed predictions

OUT = u_krige_zeroed(y0,X0,L0,XX1,LL1,50);
pred = OUT{3};
plot(x,pred,'r.','MarkerSize',15); axis([415,445,15.2,16.2]);
