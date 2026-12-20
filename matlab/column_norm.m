function M = column_norm(A);

% Normalizes the columns of A to length one

D = diag(sqrt(sum(A.*A)));

M = inv(D)*A;

