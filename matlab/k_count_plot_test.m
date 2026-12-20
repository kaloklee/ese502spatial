function results = k_count_plot(loc,sims,b,M,poly,s)

% K_COUNT_PLOT computes the raw K-function for a point population 
% in an areal lattice (with boundary file and reference measure given).
% The Cluster P-values and Uniformity P-values under the 'Randomness Hypothesis' 
% with respect to the reference measure are both saved and plotted.

%Written by: TONY E. SMITH, 1/16/05

%Programs Called: k_count.m
%
% INPUTS:
%     (i)   loc  = population location file [loc(i)=(Xi, Yi),i=1..n]
%     (ii)  sims = number of random patterns generated
%     (iii) b    = number of ticks (bins) to use on the distance axis 
%     (iv)  M    = k-vector of measure values for each of k polygons
%     (v)   poly = (n:2) matrix describing boundaries of k polygons in the form:
%
%          [1   n1
%           x11 y11 
%           x12 y12
%           .
%           .
%           x11 y11
%           2   n2
%           x21 x22
%           .
%           .
%           .
%           k   nk
%           xk1 yk1
%           .
%           .
%           xk1 yk1]
%
%     (vi)   s = optional specification of random seed. Default seed = 23311.
%                s = 1 if random seed is to be used.
%                s = 5_digit positive integer to be used as seed 


% DATA OUTPUT:

%    results.Dist = Array of distance values for bins.
%                   [Here the max pairwise distance, DDmax, is computed
%                   and distance, Dmax = DDmax/2, then defines the distance 
%                   range. Hence each bin, k = 1,.., bins, is associated 
%                   with distance value, dist(k) = (k/b)*d.]

%    results.PVal_C = Clustering P-Values under null hypothesis at each distance in D
%    results.PVal_U = Uniformity P-Values under null hypothesis at each distance in D

% SCREEN OUTPUT: (1) Plots both PVal_C and PVal_U against D
%                (2) Also displays:
%                    Dmin = Minimum distance between points in the given
%                           point pattern.(This is useful for interpreting 
%                           the resulting plot.)
%                (3) Dmax/2 = maximum distance used.


% SET Seed Value for Random Number generator


if nargin < 6
   
   seed = 23311;
   
elseif s == 1
   
   seed = 10000*rand;
   
else
   
   seed = s;
   
end


rand('seed',seed);


% CALL K_COUNT

[PVal_C,PVal_U,D] = k_count_test(loc,sims,b,M,poly);

results.Dist = D;

results.PVal_C = PVal_C;

results.PVal_U = PVal_U;


% COMPUTE Dmin

Dist = dist_vec(loc);

Dmin = min(Dist);

disp(' ');
disp(['Dmin = ',num2str(Dmin)]);
disp(' ');
disp(['Dmax/2 = ',num2str(max(Dist)/2)]);
disp(' ');


% PLOT RESULTS

plot(D,PVal_C,'k.','MarkerSize',20);

hold on;

plot(D,PVal_C,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('clustered                    P-Value                            ',...
   'Fontsize',12, 'FontWeight', 'bold');

title('CLUSTERING P-VALUES','Fontsize',12, 'FontWeight', 'bold');

pause;

clf;

plot(D,PVal_U,'k.','MarkerSize',20);

hold on;

plot(D,PVal_U,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('uniform                      P-Value                            ',...
   'Fontsize',12, 'FontWeight', 'bold');

title('UNIFORMITY P-VALUES','Fontsize',12, 'FontWeight', 'bold');