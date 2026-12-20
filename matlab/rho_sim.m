function rho_sim(n,rho,sim)

%Simulates bias of OLS estimate

u = zeros(n,1);

RHO = zeros(sim,1);

for s = 1:sim

    e = normrnd(0,1,n,1);
    
    u(1) = normrnd(0,1);

    for i = 2:n

       u(i) = rho*u(i-1) + e(i);

    end

    u1 = u(2:n);
    
    u0 = u(1:n-1);
    
    RHO(s) = (u1'*u0)/(u'*u);
    
end

rho = mean(RHO)

