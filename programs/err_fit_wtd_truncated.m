function err = err_fit_wtd_truncated(x,D,G,N)

%used in var_spher.m

%Weighted sum-of-squares:

%           
%err = sum( (Ni/(Vi)^2)*(Gi - Vi)^2 )
%

v = spher_truncated(x,D);

err = sum( (N./(v.^2)).*((G - v).^2) ) ; %Weighted Sum of Squares