function LM = moran_local_sim(res,W,sims)

%MORAN_LOCAL simulates local versions of Moran's I for mapping.

%Written by: TONY E. SMITH, 5/25/09

% INPUTS:  (i)    res = n-vector of residuals for testing%                   
%          (ii)     W = (nxn)-matrix of spatial weights with zero diagonal.
%          (iii) sims = number of simulations

% OUTPUTS: LM = n-vector of Local Moran values at each location



n = length(res);

LM = zeros(n,sims);

res_sq = res'*res;

if ~issparse(W)
    W = sparse(W);  % Be sure W is sparse
end


for s = 1:sims
    
    % P = randperm(n);
    
    R = rand(N,1);
    
    [~,P] = sort(R);  % Train's trick
    
       %Compute new data vector
    
    for i = 1:n
    
        LM(i,s) = res(P(i))*W(i,:)*res(P)/res_sq;
        
    end
    
end



