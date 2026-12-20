function PVAL = moran_local_test(z,W,sims)

%MORAN_LOCAL calculate pvals for local Moran's I for mapping. These are for
% a one-sided test of positive spatial autocorrelation.

%Written by: TONY E. SMITH, 4/09/12

% INPUTS:  (i)    z = n-vector of values for testing                   
%          (ii)   W = (nxn)-matrix of spatial weights with zero diagonal.
%          (iii)  sims = number of simulations

% OUTPUTS: PVAL = n-vector of Local Moran p-values at each location



n = length(z);

LM = zeros(n,1);

C = zeros(n,1); % Counts

z = z - mean(z); % should sum to zero

z_sq = z'*z;

if ~issparse(W)
    
    W = sparse(W);  % Be sure W is sparse
    
end

% calulate observed Local Moran

for i = 1:n
    
    LM(i) = z(i)*W(i,:)*z/z_sq;    
               
end

% start simulations

for s = 1:sims
    
    % P = randperm(n);
    
    R = rand(n,1);
    
    [~,P] = sort(R);  % Train's trick
      
    %Compute new data vector
    
    zs = z(P);
       
     LMs = zs.*(W*zs)/z_sq;

     C =  C + real(LMs >= LM)  ; %adds one whenever LMs(i) >= LM(i);
        
end

PVAL = (C + 1)./(sims + 1);



