function PVal = k_torus_perm(L,LOC,xmin,xmax,ymin,ymax,sims,D,s);

% K_TORUS_PERM tests for clustering or dispersion of a point pattern L on a
% torus using random permutations of a larger set of locations, LOC, on the
% torus.
% 
% NOTE 0: Must have Dmax <= min( xmax - xmin, ymax - ymin)/2 so that counts
%         are well defined.
% 
% NOTE 1: By convention, low P-Values here correspond to significant
%         CLUSTERING of the pattern.
% 
% NOTE 2: Ties are treated neutrally, adding .5 rather 1 to rankings.
% 
% Written by: TONY E. SMITH, 2/21/07
% 
% INPUTS:
%     (i)   L    = pattern locations,(xi,yi), of pop 
%     (ii)  LOC  = potential locations.
%     (ii)  xmin,xmax,ymin,ymax = box limits (defining torus)
%     (iv)  sims = number of simulations
%     (v)   D    = vector of distance values (ordered low to high)
%     (vi)  s    = (optional) random seed
%     
% OUTPUTS:  PVal = Vector of P-Values at each distance in D .
%
% SCREEN OUTPUT:  A plot of P-Values against distances in D.

%Check Dmax

len = xmax - xmin;

hgt = ymax - ymin;

Dmax = max(D);

if Dmax > min(len,hgt)/2
    
    error('MUST have Dmax <= min( xmax - xmin, ymax - ymin)/2')
    
end

% Initial Calculations

B = length(D);
n = size(L,1);
N = size(LOC,1);

%Construct Tiling of L

L0 = L;

L1 = [L(:,1)+len,L(:,2)];

L2 = [L(:,1)-len,L(:,2)];

L3 = [L(:,1)    ,L(:,2)+hgt];

L4 = [L(:,1)+len,L(:,2)+hgt];

L5 = [L(:,1)-len,L(:,2)+hgt];

L6 = [L(:,1)    ,L(:,2)-hgt];

L7 = [L(:,1)+len,L(:,2)-hgt];

L8 = [L(:,1)-len,L(:,2)-hgt];

LL = [L0;L1;L2;L3;L4;L5;L6;L7;L8]; %Full Tiling


%************************
%COMPUTE COUNTS for L
%************************

%Compute pairwise distances

C = point_counts(L,LL,D); %Overcounts by one, but has no effect on test.

%Compute Output

C0 = sum(C) ; %sum columns of C to get total counts

count = zeros(1,B);

%Start Simulations

if exist('s')
    
    rand('seed',s);
    
end

i = 1 ;

index = 10 ;

while i <= sims   
          
    I = randperm(N);
    
    I0 = I(1:n);
    
    L = LOC(I0,:); %new locations   
    
    
    %Construct Tiling of L

    L0 = L;

    L1 = [L(:,1)+len,L(:,2)];

    L2 = [L(:,1)-len,L(:,2)];

    L3 = [L(:,1)    ,L(:,2)+hgt];

    L4 = [L(:,1)+len,L(:,2)+hgt];

    L5 = [L(:,1)-len,L(:,2)+hgt];

    L6 = [L(:,1)    ,L(:,2)-hgt];

    L7 = [L(:,1)+len,L(:,2)-hgt];

    L8 = [L(:,1)-len,L(:,2)-hgt];

    LL = [L0;L1;L2;L3;L4;L5;L6;L7;L8]; %Full Tiling

    CC = point_counts(L,LL,D); %Overcounts by one, but has no test effect.

    %Compute count totals

    C = sum(CC) ; %sum columns of C to get total counts
    
    %Increment count
   
    inc = (C > C0) + .5*(C == C0);      
      
    count = count + inc;    
   
    if 100*(i/sims)>= index
      
      disp(['percent_done = ', num2str(index)]);
      
      index = index + 10;
     
    end
   
    i = i + 1 ;
   
end %while


%Compute p-values 


PVal = count/(sims+1) ; %Small if attraction is strong 

