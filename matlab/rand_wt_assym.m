function W = rand_wt_assym(n,s)

% This version allows assymetries

% This function produces (full) random n-square symmetric weight matrices
% with zero diag and sparseness, s. W is normalized to have unit max
% eigenvalue.
%
%INPUTS:  n = dimension
%         s = sparseness (approx fraction of nonzero elements)

W = full( sprand(n,n,.2) );

W = W - diag(diag(W));

isreal(eig(W));