function W = unimodal_kernel_surface(D,b,k1,k2)

% INPUTS:  D = (Dij) = distance matrix
%          b = bandwidth
%         k1 = inner exponent  
%         k2 = ouyter exponent
%
% MODEL:                       
%         Wi = [1 - (di/b)^k1]^k2 , di <= b
%            = 0  ,  di > b
%
% OUTPUT: W = Weight vector at distances D.

N = size(D,1);

W = zeros(N,N);

for i = 1:N
    
    for j = 1:N
        
        if D(i,j) < b
            
            W(i,j) = [1 - (D(i,j)/b)^k1]^k2;
            
        end
        
    end
    
end

W = W;



