function Moran_vs_rho(W)

[n,~] = size(W);

N = 10000;

E = randn(n,N);

R = zeros(N,1);

R0 = zeros(N,1);

WW = W'*W;

for i = 1:N
    
    e = E(:,i);
    
    num = e'*W*e;
    
    R(i) = num/(e'*WW*e);
    
    R0(i) = num/(e'*e); 
    
end

[mean(R) mean(R0)]

[median(R) median(R0)]

hist_ts(R,30);

% pause; 
% 
% hist_ts(R0,25);