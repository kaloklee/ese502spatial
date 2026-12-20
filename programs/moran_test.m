function W = moran_test(n)

A = sprand(n,n,.05); 

W = A'*A;

W = W - diag(diag(W));

density = sum(sum(W))/(n*(n-1));

% W = full(spones(W));

% W = full(row_norm(W));

V = (W + W')/2;

M = eye(n) - (1/n)*ones(n,n);

s = n/sum(sum(W));

E = eig(M*V*M); s*[min(E),max(E)];

display([s*min(E),s*max(E),density]);