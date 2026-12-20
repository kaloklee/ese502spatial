function PVal = k_torus_perm_plot(L,LOC,xmin,xmax,ymin,ymax,sims,D,s)

% K_TORUS_PERM tests for clustering or dispersion of a point pattern L on a
% torus using random permutations of a larger set of locations, LOC, on the
% torus.

%NOTE 1: By convention, low P-Values here correspond to significant ATTRACTION between 
%        patterns.
%NOTE 2: Ties are treated neutrally, adding .5 rather 1 to rankings.

%Written by: TONY E. SMITH, 2/23/07

% INPUTS:
%     (i)   L     = locations of pop1
%     (ii)  LOC   = locations on the torus
%     (iii) xmin,xmax,ymin,ymax = box limits
%     (iv)  sims = number of random shifts
%     (v)   D    = vector of distance values at which to measure k12-values
%     (vi)   s    = optional specification of random seed. Default seed = 23311.
%                  s = 1 if random seed is to be used.
%                  s = 5_digit positive integer to be used as seed 


% OUTPUTS:  PVal = Vector of P-Values at each distance in D .

%Functions called: k12_shift

% SCREEN OUTPUT:  A plot of P-Values against distances in D.


% Compute Initial Seed

if ~exist('s')    
  
   s = round(100000*rand(1));   
  
end



%Call K12_TORUS_PERM

PVal = k_torus_perm(L,LOC,xmin,xmax,ymin,ymax,sims,D,s);


% SCREENPLOT OF RESULTS

plot(D,PVal,'k.','MarkerSize',20);

hold on;

plot(D,PVal,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

plot(D,1-SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('clustered                    P-Value                   dispersed',...
   'Fontsize',12, 'FontWeight', 'bold');


