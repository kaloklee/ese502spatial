
function err = err_fit_truncated_zeroed(x,u,D,G)

%used in var_spher_truncated.m

v = spher_truncated_zeroed(x,D);

err = sqsum(u,G,v) ;