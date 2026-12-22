function [w,d,C] = krige_wts(p,X,x);

% This function computes Kriging weights at x based on exponential
% covariogram.

% p = covariogram wts
% X = data pts
% x = prediction pt

D = distance_mat([x;X]);

r = p(1); s = p(2); a = p(3);

C = (s-a).*exp(-3*D./r);

n = size(C,1);

for i = 1:n
    
    C(i,i) = s;
    
end

c = C(1,2:end);
V = C(2:end,2:end);

w = c*inv(V);

d = D(1,2:end);



