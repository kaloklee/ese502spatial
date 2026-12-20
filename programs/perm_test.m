function M = perm_test(X,m,sims,mu)

n = length(X);

M = zeros(sims,1);

ctr = 1;

for i = 1:1000
    
    I = randperm(n);
    
    I = I(1:m); %subset
    
    M(i) = mean(X(I,1));
    
    if M(i) >= mu
        
        ctr = ctr + 1;
        
    end
    
end

pval = ctr/(1+sims);

disp(['p-value = ',num2str(pval)]);

hist_ts(M,25);
    
    
    