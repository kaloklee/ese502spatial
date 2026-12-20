function err = err_fit_zeroed(x,u,D,G)

%This form of err_fit forces nugget to zero

%INPUTS: x = [r,s] = [range,sill];


v = spher_zeroed(x,D);

err = sqsum(u,G,v) ;