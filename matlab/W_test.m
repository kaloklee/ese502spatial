function W_test(n)

% This program examines ||Wu||/||u||


W = sprand(n,n,.5);

w = ones(n-1,1);

W = W + diag(w,1); %ensure connected

W = W - diag(diag(W));

W = row_norm(W);

M = 10000;

% U = randn(n-1,M);
% 
% U(n,:) = - sum(U); %make u sum to zero.

U = randn(n,M);

R = zeros(M,1);


for i = 1:M
    
    u = U(:,i);
    
    R(i) = (norm(W*u)/norm(u))^2;   
   
end

% P = (R > 1);
% 
% F = sum(P)/M;
% 
% if F > .1
%     
%     W = full(W)
%     
% end
% 
% disp(['Fraction = ',num2str(F)]);
% 

mean_W = sum(sum(W.*W))/n;

disp(['mean = ',num2str(mean(R)),' mean_W = ',num2str(mean_W)]);
     
