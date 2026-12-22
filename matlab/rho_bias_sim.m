function rho_bias_sim(W)

n = size(W,1);

Z = zeros(n,3);

WW = W*W;

for i = 1:10000
    
    e = randn(n,1);
    
%     Z(i) = (e'*W'*W*e)/(e'*e);

    rho = (e'*W*e)/(e'*WW*e);
    corr = (e'*W*e)/sqrt((e'*e)*(e'*WW*e));
    I = (e'*W*e)/(e'*e);
    Z(i,:) = [rho corr I];
end

mean(Z)
    
    