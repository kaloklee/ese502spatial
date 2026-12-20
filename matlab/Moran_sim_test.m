function [I,R,RHO] = Moran_sim_test(W,sims);

% This program examines ||Wu||/||u||


n = size(W,1);

U = randn(n,sims);

I = zeros(sims,1);
R = zeros(sims,1);
RHO = zeros(sims,1);

WW = W'*W;

for i = 1:sims
    
    u = U(:,i);
    
    I(i) = u'*W*u/(u'*u);
    
    R(i) = u'*W*u/(norm(u)*norm(W*u));
    
    RHO(i) = u'*W*u/(u'*WW*u); 
    
end


disp(['mean_I = ',num2str(mean(I))]);
disp(['mean_R = ',num2str(mean(R))]);    
disp(['mean_RHO = ',num2str(mean(RHO))]);    
