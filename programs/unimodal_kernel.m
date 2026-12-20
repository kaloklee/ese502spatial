function W = unimodal_kernel(D,b,k1,k2)


% INPUTS:  D = (d1,..,dN) = distances%
%          b = bandwidth
%         k1 = inner exponent  
%         k2 = ouyter exponent
%
% MODEL:                       
%         Wi = [1 - (di/b)^k1]^k2 , dij <= b
%            = 0  ,  di > b
%
% OUTPUT: W = Weight vector at distances D.

D = sort(D); % Be sure order is ascending

N = length(D) ;

rows = find(D > 0); % positive rows

d_pos = min(min(D(rows)));  %calculates min positive distance  

if b < d_pos        

    error(['BANDWIDTH MUST EXCEED SMALLEST POSITIVE DISTANCE = ',num2str(d_pos)]);

end

U = ones(N,1); %Unit column vector

% W = (U - (D/b).^k1).^k2;

rows = find(D <= b);

max_r = max(rows);

D0 = D([1:max_r]); % positive part

U0 = ones(1,length(D0));

W0 = (U0 - (D0/b).^k1).^k2;

% W0 = flip(W0);
 
W = zeros(1,N);

W(1:max_r) = W0;




plot(D,W,'k','LineWidth',2);