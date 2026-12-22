function Pval = moran_test_sim(X,W,I0,sims)

%MORAN_SIM estimates the actual distribution of Moran's I under
%the null hypothesis, rho = 0. This is used to calculated actual
%P-values for observed I.

%INPUTS:  X = (n x k) matrix of explanatory variables
%         W = (n x n) weight matrix
%        I0 = Observed value of I
%      sims =  number of simulations (default = 10000)
%
%OUTPUT; Pval = P-value for I where by assumption, small P denotes
%               significant positive spatial autocorrelation.
%
%SCREEN OUTPUT: Histogram of I-distribution plus a red verticle line
%               to indicate the position of I0.


if nargin == 3
    
    sims = 10000;
    
end

[n,k] = size(X);

X = [ones(n,1),X]; %add unit vector

M = eye(n) - X*inv(X'*X)*X';

E = normrnd(0,1,n,sims);

I = zeros(sims,1);

G = M*W*M;

count = 0;  %count of excedences

for i = 1:sims
    
    e = E(:,i);
    
    I(i) = (e'*G*e)/(e'*M*e);
    
    if I(i) >= I0
        
        count = count + 1;
        
    end
    
end

%Calculate Pval

Pval = (count +1)/(sims + 1);

mu_hat= mean(I);

mu = trace(M*W*M)/(n - (k + 1));

disp(' ');
disp(['P-value for I = ',num2str(Pval)]);
disp(' ');
disp(['simulated mean value of I = ',num2str(mu_hat)]);
disp(' ');
disp(['theoretical mean value of I = ',num2str(mu)]);

[n0,x0] = hist_ts(I,25); 

y = [0 max(n0)/4];

x = I0*ones(1,2);

hist_ts(I,25); hold on;

if max(x0) < I0  
    
    hold on;
    
    del = (I0 - min(x0))/30;
    
    XL = xlim;
    
    xmax = I0 + del;
    
    xlim([XL(1),xmax]);    
       
end

plot(x,y,'r','LineWidth',5); 

title('Distribution of I Values','Fontsize',12, 'FontWeight', 'bold');







    
    
    
     





