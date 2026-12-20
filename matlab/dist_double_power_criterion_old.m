function crit = dist_double_power_criterion(k1,a1,b1,a2,b2)

kk2 = log(a2)/log( 1 - b2^k1);
    
kk1 = log( 1 - a1^(1/kk2) )/log(b1);

crit = (kk1 - k1)^2;