function [k1,k2] = dist_double_power_calib(a1,b1,a2,b2)

low = 1;
high = 200;

k1 = fminbnd('dist_double_power_criterion',low,high,[],a1,b1,a2,b2) ;

k2 = log(a2)/log( 1 - b2^k1);