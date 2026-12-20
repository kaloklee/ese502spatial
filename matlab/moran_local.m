function LM = moran_local(res,W)

%MORAN_LOCAL computes the local version of Moran's I for mapping.

%Written by: TONY E. SMITH, 5/25/09

% INPUTS:  (i)  res = n-vector of residuals for testing%                   
%          (ii)   W = (nxn)-matrix of spatial weights with zero diagonal.

% OUTPUTS: LM = n-vector of Local Moran values a each location



n = length(res);

LM = zeros(n,1);

res_sq = res'*res;

for i = 1:n
    
    LM(i) = res(i)*W(i,:)*res/res_sq;
            
end



