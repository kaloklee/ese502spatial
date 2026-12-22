function W = rho_bias_sim_W(n)

W1 = sprand(n,n,.2); % yields 0-1 matrix

W2 = rand(n,n);

W = W1.*W2; % assigns random values to ones. 

W = full(max(W,W')); % Symmetrize

W = W - diag(diag(W));

W = W/max(eig(full(W)));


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
    
    