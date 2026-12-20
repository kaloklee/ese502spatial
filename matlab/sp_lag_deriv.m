function sp_lag_deriv(lam,y,X,W)

del = .0001;

n = length(y);

I = eye(n);

B = I - lam*W;

Bdel = I - (lam + del)*W;

X = [ones(n,1),X];

M = I - X*inv(X'*X)*X';

val = real(eig(W));

L = log(det(B)) - (n/2)*log(y'*B'*M*B*y);

Ldel = log(det(Bdel)) - (n/2)*log(y'*Bdel'*M*Bdel*y);

D1 = (Ldel - L)/del;

num = n*y'*M*W*y - lam*n*y'*W'*M*W*y;

denom = y'*B'*M*B*y;

K1 = num/denom;

vv = val./(1 - lam*val);

K2 = sum(vv);

DD1 = K1 - K2;

[D1,DD1]