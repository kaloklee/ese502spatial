function [S0,flag] = variogram_find(n,sims);

% Use variogram_check to find bad case.

flag = 0;
ctr = 0;

S0 = zeros(n,2);

while (flag == 0)&(ctr < sims)
    
    [S,Dist,G,C,D,V]= variogram_check(n);
    
    d = min(diag(D));
    
    if d < 0
        
       flag = 1
       
       S0 = S;
        
    end
    
    ctr = ctr + 1;
    
end