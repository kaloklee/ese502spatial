function [BETA,LAM,V] = sp_lag_reml_sim(X,W,lam,v,b,sims)

LAM = zeros(sims,1);

V = zeros(sims,1);

n = size(X,1);

X = [ones(n,1),X];

k = size(X,2);

BETA = zeros(k,sims);

I = eye(n);

B = I - lam*W;

Xb = X*b;

H = I - X*inv(X'*X)*X';

WH = W*H;

HW = H*W;

WHW = W'*HW;

I = eye(n);

invB = inv(B);

sig = sqrt(v);

E = randn(n,sims);

for s = 1:sims
    
    e = sig*E(:,s);  % so e ~ N(0,var*I)
    
    y = invB*(Xb + e);
    
    lam = (y'*HW*y)/(y'*WHW*y);
           
    LAM(s) = lam;
    
    B1 = I - lam*W;
        
    V(s) = (1/(n-k))*(y'*B1*H*B1*y);
    
    BETA(:,s) = X\(B1*y);
    
end

lam = mean(LAM);

disp(' ');
disp(['lam_mean = ',num2str(lam)]);
disp(' ');

v = mean(V);

disp(['v_mean = ',num2str(v)]);
disp(' ');

b = mean(BETA');
disp(' ');

disp(['b_mean = ',num2str(b)]);
    
    
    
    
    
    




    
    
    