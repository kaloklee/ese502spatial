function PVal = k2_diff(loc,n1,sims,D,s)


%K2_DIFF does the calculations for K2_DIFF_PLOT.

%NOTE 1: By convention, P-Values at each distance h are heredefined to be  
%        the probability of getting a frequency count greater than the given
%        value IF pop1 were a random draw from pop1 + pop2. So low P-Values 
%        correspond to significant CLUSTERING of pop1 vs pop2.

%NOTE 2: Ties are treated neutrally, adding .5 rather 1 to rankings.

%Written by: TONY E. SMITH, 6/18/99

%Programs Called: k2ct_glo
%
% INPUTS:
%     (i)   loc  = combined location file [loc(i)=(Xi, Yi),i=1..n]
%                  where n = n1 + n2. It is assumed that points for
%                  pop1 are in the first n1 rows.]
%     (ii)  n1  = size of pop1.
%     (iii) sims = number of relabelings
%     (iv)  D    = vector of distance values at which to measure clustering.
%     (v)   s    = seed for random number generator

% OUTPUTS:  PVal = Vector of P-Values at each distance.


%compiling initializations

%mbintscalar(n1);

%mbintscalar(sims);

%mbintscalar(s);

rand('seed',s);

[n,junk] = size(loc) ;

n2 = n - n1;

B = length(D);


%Compute counts for Pop1

Dist = dist_list(loc);

S1 = [1:n1];
S2 = [n1+1:n];

L1 = loc(S1,:);
L2 = loc(S2,:);

C1o = k2ct_glo(L1,D) ;
C2o = k2ct_glo(L2,D) ;

C0 = (1/n1^2)*C1o - (1/n2^2)*C2o; %Density corrected


count = zeros(1,B);

%Start Simulations

i = 1 ;

index = 10 ;


while i <= sims
   
   %Form random relabeled sample
   
   %[list,s] = rand_perm(n,s) ;
   
   list = randperm(n);
   
   S1 = list(1:n1) ;
   S2 = list(n1+1:n);
   
   L1 = loc(S1,:);
   L2 = loc(S2,:);
   
     
   %Add to order counts
   
   C1 = k2ct_glo(L1,D);
   C2 = k2ct_glo(L2,D);
   
   C = (1/n1^2)*C1 - (1/n2^2)*C2; %Density Corrected
   
   inc = zeros(1,B);
   
   for j = 1:B
      
      if C(j) > C0(j)
         
         inc(j) = 1;
         
      elseif C(j) == C0(j)
         
         inc(j) = 0.5;
         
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
   
end


%Compute p-values

u = ones(1,B);

PVal = count ./ ((sims+1)*u) ;

