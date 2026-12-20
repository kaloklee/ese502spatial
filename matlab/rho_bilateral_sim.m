function rho_bilateral_sim(n,rho,sim)

%Simulates bias of OLS estimate

u = zeros(n,1);

W = zeros(n,n);

W = W + diag(ones(n-1,1),1) + diag(ones(n-1,1),-1);

W = row_norm(W);

B = inv(eye(n) - rho*W);

RHO = zeros(sim,1);

for s = 1:sim

    e = normrnd(0,1,n,1);
    
    u = B*e;   
    
    RHO(s) = (u'*W'*u)/(u'*W'*W*u);
    
end

rho = mean(RHO)

