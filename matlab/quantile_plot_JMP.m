function quantile_plot_JMP(y);

% This is the normal quantile plot for data y with 95% Confidence Bands as
% done by Lilliefors.

z = zscore(y);

z = sort(z);

n = length(z);

% perform lillietest in Matlab to get critical value, c, for a test of size
% alpha = .05 (default)

[h,p,k,c] = lillietest(y); % c here is more accurate than in JMP.

% now calculated phi values and plot data points

p = ([1:n] - (1/2))/n;

phi = norminv(p);

plot(phi,z,'k.','MarkerSize',14);

axis image

% scale plot

z_max = max(z);

z_min = min(z);

phi_max = max(phi);

phi_min = min(phi);

del = max(phi_max-phi_min, z_max-z_min)/20;

axis([phi_min - del,phi_max + del,z_min - del,z_max + del]);

hold on;

% next plot upper and lower intervals

eps = 10^(-10);

upper = norminv(min(p + c, 1 - eps));

lower = norminv(max(p - c, eps));

if max(upper) < norminv(1 - eps)      

    plot(phi,upper,'r','LineWidth',1,'LineStyle','--');
    
else % must truncate range of phi
    
    rows = find(upper == max(upper));
    
    r = min(rows);
    
    plot(phi(1:r),upper(1:r),'r','LineWidth',1,'LineStyle','--');
    
end

hold on;

if min(lower) > norminv(eps)      

    plot(phi,lower,'r','LineWidth',1,'LineStyle','--');
    
else
    
    rows = find(lower == min(lower));
    
    r = max(rows);
    
    plot(phi(r:end),lower(r:end),'r','LineWidth',1,'LineStyle','--');
    
end

hold on;


plot(phi, phi,'r','LineWidth',1);
