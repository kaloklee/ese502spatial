function cov_test(n,k);

W = rand_wt_assym(n,.2);

I = eye(n);

B = I - .5*W ;

invB = inv(B);

X = [ones(n,1), rand(n,2)];

M = invB*(I-X*inv(X'*X)*X')*invB';

MM = invB*(I-X*inv(X'*X)*X')*B;

% [trace(I-X*inv(X'*X)*X'),trace(M),trace(MM)]

trace(inv(B'*B))/n