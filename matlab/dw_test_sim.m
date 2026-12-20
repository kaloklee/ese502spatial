function pval = dw_test_sim(X,N,dw)

%DURBIN_WATSON simulation test

%INPUTS: X  = design matrix (including intecept)
%        N  = number of simulations for the test
%        dw = observed DW values.

[n,k] = size(X);

M = eye(n) - X*inv(X'*X)*X';

A = diag(2*ones(n,1)) + diag(-ones(n-1,1),1) + diag(-ones(n-1,1),-1);

A(1,1) = 1;

A(n,n) = 1;

A = sparse(A);

eps = normrnd(0,1,n,N);

DW = zeros(N,1);

for i = 1:N
    
    e = M*eps(:,i);
    
    DW(i) = e'*A*e/(e'*e);
    
end

pval = (sum(DW < dw))/N;

disp(['P-VALUE = ',num2str(pval)]);

%hist_ts(DW,25); 




