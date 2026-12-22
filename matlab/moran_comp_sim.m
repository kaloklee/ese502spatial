function [Moran,Corr,Rho] = moran_comp_sim(X,W,sims);

% MORAN_COMP_SIM estimates the actual distributiond of Moran's I, Corr, and Rho under
% the null hypothesis of independence. These results are plotted using
% ksdensity.m.

%INPUTS:  X = (n x k) matrix of explanatory variables
%         W = (n x n) weight matrix
%      sims =  number of simulations (default = 10000)
%
%OUTPUT; Pval = P-value for I where by assumption, small P denotes
%               significant positive spatial autocorrelation.
%
%SCREEN OUTPUT: Histogram of I-distribution plus a red verticle line
%               to indicate the position of I0.


if nargin == 2
    
    sims = 10000;
    
end

[n,k] = size(X);

X = [ones(n,1),X]; %add unit vector

M = eye(n) - X*inv(X'*X)*X';

E = normrnd(0,1,n,sims);

Moran = zeros(sims,1);

Corr = zeros(sims,1);

Rho = zeros(sims,1);

G = M*W*M;

GG = G*G;

for i = 1:sims
    
    e = E(:,i);
           
    Moran(i) = (e'*G*e)/(e'*M*e);
    
    Corr(i) = (e'*G*e)/(norm(G*e)*norm(e));
    
    Rho(i) = (e'*G*e)/(e'*GG*e);    
    
end

% plot Rho results

[f,xi]= ksdensity(Rho);

plot(xi,f,'k','LineWidth',3);

hold on;

% plot Corr results

[f,xi]= ksdensity(Corr);

plot(xi,f,'LineWidth',3);

hold on;

% plot Moran results

[f,xi]= ksdensity(Moran);

plot(xi,f,'r','LineWidth',3);








    
    
    
     





