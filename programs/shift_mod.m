%SHIFT_MOD shifts random pattern mod(.5)

X = rand(20,1);

Y = rand(20,1);

plot(X,Y,'.');

pause;

XX = mod(X - .5,1);

YY = mod(Y - .5,1);

plot(XX,YY,'.r')




