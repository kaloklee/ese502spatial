
function err = err_fit_truncated(x,u,D,G)

%used in var_spher_truncated.m

v = spher_truncated(x,D);

err = sqsum(u,G,v) ;