function PVal = k_count_torus_plot(L,xmin,xmax,ymin,ymax,sims,D,s);

% K_COUNT_TORUS looks at clustering or dispersion of a point pattern on a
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
%     (i)   L  = locations,(xi,yi), of pop 1
%     (ii)  xmin,xmax,ymin,ymax = box limits (defining torus)
%     (iv)  sims = number of simulations
%     (v)   D  = vector of distance values (ordered low to high)
%     (vi)  s  = (optional) random seed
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

nn = size(LL,1);

%************************
%COMPUTE COUNTS for L
%************************

%Compute pairwise distances

C = point_counts(L,LL,D);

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
          
    R = rand(n,2);
    
    L = [len*R(:,1) + xmin, hgt*R(:,2) + ymin];
    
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

    CC = point_counts(L,LL,D);

    %Compute Output

    C = sum(CC) ; %sum columns of C to get total counts
   
    inc = zeros(1,B);
   
    for j = 1:B
      
      if C(j) > C0(j)
         
         inc(j) = 1;
         
      elseif C(j) == C0(j)
            
         inc(j) = .5;
            
      else  
         
         inc(j) = 0;
         
      end
      
    end
      
    count = count + inc;    
   
    if 100*(i/sims)>= index
      
      disp(['percent_done = ', num2str(index)]);
      
      index = index + 10;
     
    end
   
    i = i + 1 ;
   
end %while


%Compute p-values 


PVal = count/(sims+1) ; %Small if attraction is strong 

% PLOT RESULTS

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


