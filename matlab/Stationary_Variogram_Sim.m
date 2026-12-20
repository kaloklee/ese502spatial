%STATIONARY_VARIOGRAM_SIM simulates random fields with 
% (r,s,a) = (3,2,1) for a given set of 1000 points, pts, 
%in a 10-mile square defined by bnd.

%Assumes that Stationary_Dat.mat is in workspace.

z = cov_stat(y,pts,1);

M = [pts,zz];

OUT = var_spher_plot_test(M);