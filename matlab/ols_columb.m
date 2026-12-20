% PURPOSE: An example using ols() and prt()
%     
% ordinary least-squares estimation
%---------------------------------------------------
% USAGE: ols_d
%---------------------------------------------------

%assumes that columbus.mat is in workspace

vnames = strvcat('constant','income','house_val');

% do ols regression
result = ols(y,X); 

% print the output
prt(result,vnames);

