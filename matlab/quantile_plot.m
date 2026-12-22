function quantile_plot(y,sims);

% QUANTILE_PLOT does a quantile plot of iid samples with 
% simulated 95% confidence bounds on the plot.

% INPUTS:      y = vector of samples
%             
%           sims = (optional) number of simulations to be used in confidence bounds
%                  Default: = 1000
%
% Written by: T.E.SMITH, 5-1-2016 
% 
% L.A. Escobar, W.Q. Meeker
% Statistical Methods for Reliability Data
% Wiley-Interscience Publication, New York (1998)

%


if nargin < 3
   
   sims = 1000;
   
end

z = zscore(y);

z = sort(z);

n = length(z);

%Now simulated studentized residuals

Z = zeros(sims,n);

for i = 1:sims
   
   yi = randn(1,n);
   
   zi = zscore(yi);
   
   zi = sort(zi);
   
   Z(i,:) = zi;
    
end

lower = prctile(Z,2.5);

% mid = prctile(Z,50);

upper = prctile(Z,97.5);

x = ([1:n] - (1/2))/n;

phi = norminv(x);

plot(phi,z,'k.','MarkerSize',12);

axis image

hold on;

plot(phi,upper,'r','LineWidth',1,'LineStyle','--');

hold on;

plot(phi,lower,'r','LineWidth',1,'LineStyle','--');

hold on;

plot(phi,phi,'r','LineWidth',1);








