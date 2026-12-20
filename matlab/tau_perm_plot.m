function PVAL = tau_perm_plot(L1,L2,N,poly,sims,D,s)

%TAU_PERM compares two point populations L1,L2 by doing cell counts for each with respect
%to radial distances in D and N random reference points in a given area POLY containing the 
%points. These points are sampled (by rejection sampling) subject to the additional condition
%that each point have at least one positive cell count for the smallest radii (Dmin). [This 
%avoids the problem of many double-zero counts, that tend to obscure the results for small
%radii.] P-values are then computed, reflecting significant attraction and/or repulsion 
%between these patterns.

%NOTE 1: By convention, low P-Values here correspond to significant ATTRACTION between 
%        patterns.
%NOTE 2: Ties are treated neutrally, adding .5 rather 1 to rankings.

%Written by: TONY E. SMITH, 5/6/03

% INPUTS:
%     (i)   L1     = locations of pop1
%     (ii)  L2     = locations of pop2
%     (iii) sims   = number of random reference points
%     (iv)  poly   = ([x11,x12],...,[xk-1,1,xk-1,2],[x11,x12])
%                  = (k:2)-matrix of points defining polygon
%                    (Note: last point must be same as first!)
%     (v)      D   = vector of distance values at which to measure k12-values.
%     (vi)     s   = optional specification of random seed. Default seed = 23311.
%                    s = 1 if random seed is to be used.
%                    s = 5_digit positive integer to be used as seed 


% OUTPUTS:  PVal = Vector of P-Values at each distance in D .

% SCREEN OUTPUT:  A plot of P-Values against distances in D.


% Compute Initial Seed

if nargin == 6
   
   %s = 23311;  %forest seed (default)   
    
   s = 95013; %pattern_1 (N = 100,sims = 99)
   
elseif s == 1
   
   s = round(100000*rand(1))
   
else
   
   s = s;
   
end

% Call TAU_PERM

PVAL = tau_perm_0(L1,L2,N,poly,sims,D,s);

%SCREEN OUTPUT: Plot of PVal against D

plot(D,PVAL,'k.','MarkerSize',20);

hold on;

plot(D,PVAL,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

plot(D,1 - SIG,'r--');


xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('attraction                   P-Value                    repulsion',...
   'Fontsize',12, 'FontWeight', 'bold');

