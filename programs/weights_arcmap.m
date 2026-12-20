function L = weights_arcmap(W);

% This converts a Matlab weight matrix, W, into ArcMap input format.

n = size(W,1);

nn = n^2; 

L = zeros(nn,3);

L(:,1) = kron([1:n]',ones(n,1)); % ID column

L(:,2) = kron(ones(n,1),[1:n]'); % NID column

L(:,3) = reshape(W,nn,1);

