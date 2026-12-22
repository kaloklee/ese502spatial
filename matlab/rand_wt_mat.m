function W = rand_wt_mat(n,s)

% This function produces (full) random n-square symmetric weight matrices
% with zero diag and sparseness, s. W is normalized to have unit max
% eigenvalue.
%
%INPUTS:  n = dimension
%         s = sparseness (approx fraction of nonzero elements)

W1 = sprand(n,n,s);

W2 = rand(n,n);

W = W1.*W2; % changes 1's to numbers in (0,1)

W = full(max(W,W'));

W = W - diag(diag(W));

W = W/max(eig(full(W)));