function W0 = truncation_mat(W,L,d)

% TRUNCATION_MAT computes distances (in lat-lon) from L and uses d/42 as an
% approximate distance cutoff in miles to truncate values W(i,j) to zero whenever
% the distance from L(i,:) to L(j,:) exceeds d miles. Then W is truncated
% to only those values <= d/42, and then is row normalized.

D = distance_mat(L);  %computes distances in lat-lon

WW = (D <= d/42);

W0 = W.*WW;

W0 = row_norm(W0);