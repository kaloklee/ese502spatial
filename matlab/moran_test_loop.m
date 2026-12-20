function W = moran_test_loop(n,sims)

m = 0;

M = eye(n) - (1/n)*ones(n,n);

for i = 1:sims
    
    A = sprand(n,n,.5); 

    W = A'*A;

    W = W - diag(diag(W));

    density = sum(sum(W))/(n*(n-1));

    % W = full(spones(W));

    % W = full(row_norm(W));

    V = (W + W')/2;  

    s = n/sum(sum(W));

    E = eig(M*V*M); 
    
    if m <= s*max(E)
        
        m = s*max(E);
        
    end

end

display(m);