function Z = slm_pval_check(X,W,val,beta,sig,rho,sims);

% simulute z values for slm parameters

[n,k] = size(X);

X0 = [ones(n,1),X];

B = eye(n)-rho*W;

invB = inv(B);

Xr = invB*X0; 

Z = zeros(k+2,sims);

% Check Ho for Pale;

beta(3) = 0;

% Start Sims

for i = 1:sims  
           
    y = Xr*beta + sig*invB*normrnd(0,1,n,1); % Simulate y 
    
    Z(:,i) = slm_silent(y,X,W,val); % record z-scores
    
end
    