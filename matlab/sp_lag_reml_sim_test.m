function [BETA,LAM0,LAM,V] = sp_lag_reml_sim_test(X,W,lam,v,b,sims)

LAM = zeros(sims,1);

LAM0 = zeros(sims,1);

V = zeros(sims,1);

n = size(X,1);

X = [ones(n,1),X];

k = size(X,2);

BETA = zeros(k,sims);

I = eye(n);

[U,D] = eig(full(W));

invU = inv(U);

if max(max(abs(W - U*D*invU))) > 10^(-8)
    
    error('check spectral decomp of W');
    
end

vals = diag(D);

B = I - lam*W;

invB = U*diag(1./(1 - lam*vals))*invU;

Xb = X*b;

H = I - X*inv(X'*X)*X';

WH = W*H;

HW = H*W;

WHW = W'*HW;


sig = sqrt(v);

E = randn(n,sims);

for s = 1:sims
    
    e = sig*E(:,s);  % so e ~ N(0,var*I)
    
    y = invB*(Xb + e);
    
    rho_0 = (y'*HW*y)/(y'*WHW*y);
    
    LAM0(s) = rho_0;
    
    B0 = I - rho_0*W;
    
    BHB_0 = B0*H*B0;
    
    invB0 = U*diag(1./(1 - rho_0*vals))*invU;
    
    v0 = (1/(n-k))*(y'*BHB_0*y);
    
    bias = v0*trace(invB0*WH)/(y'*WHW*y);
    
    rho = rho_0 - bias;
    
    % try iteration
    
    del = abs(rho - rho_0);
    
    ctr = 1 ; 
    
    while del > .001
        
        rho_t = rho;
        
        B1 = I - rho*W;
        
        invB1 = U*diag(1./(1 - rho*vals))*invU;
        
        v_t = (1/(n-k))*(y'*B1*H*B1*y);
        
        bias = v_t*trace(invB1*WH)/(y'*WHW*y);
        
        rho = rho_0 - bias;
        
        del = abs(rho_t - rho);
        
        ctr = ctr + 1;
        
%         if ctr > 50
%             
%             ctr = ctr;
%             
%         end
        
    end
            
    
    LAM(s) = rho;
    
    B1 = I - rho*W;
        
    V(s) = (1/(n-k))*(y'*B1*H*B1*y);
    
    BETA(:,s) = X\(B1*y);
    
end

lam = mean(LAM);
lam0 = mean(LAM0);

disp(' ');
disp(['lam_mean = ',num2str(lam),'  lam0_mean = ',num2str(lam0)]);
disp(' ');

v = mean(V);

disp(['v_mean = ',num2str(v)]);
disp(' ');

b = mean(BETA');
disp(' ');

disp(['b_mean = ',num2str(b)]);
    
    
    
    
    
    




    
    
    