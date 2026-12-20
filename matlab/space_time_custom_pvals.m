function results = space_time_custom_pvals(LT,sims,D,T)

%SPACE_TIME_CUSTOM_PVALS computes space-time K-function for a given 
% space-time pattern and given set of distances, D, and times, T. In
% addition, it computes the (cluster) P-values for a set of random time 
% relabelings of that pattern. 

%Written by: TONY E. SMITH, 3/2/05

%Functions called: space_time_custom_ct.m
%
% INPUTS:
%     (i)   LT   = location-time file [loc(i)=(Xi,Yi,Ti),i=1..n]
%     (ii)  sims = number of relabelings
%     (iii)    D = nD-vector of distances
%     (iv)     T = nT-vector of times

% OUTPUTS: 1x4)-structure, results
%     (i)    results.cdf   = (nD x nT) matrix of CDF values for original pattern.
%     (ii)   results.pvals = (nD x nT) matrix of P-values.



% rand_seed = 100000*rand(1,1)
% 
% rand('seed',rand_seed);

%rand('seed',21855); %gives Lymph_Space_Time_PVals.fig

m = size(LT,1) ;

%Compute pairwise distances and Dmax

DIST = zeros(m*(m-1)/2, 1) ; %vector of pairwise distances

i = 1;

k = 1 ;  %counter for DIST.

while i < m
   
   j = i + 1 ;
   
   while j <= m
      
      DIST(k) = norm(LT(i,1:2) - LT(j,1:2));
                     
      j = j + 1 ;
      
      k = k + 1 ;
      
   end
   
   i = i + 1 ;
   
end

%Compute CDF for LT

CDF = space_time_custom_ct(LT,D,T,DIST) ;

nD = length(D);

nT = length(T);

COUNT = ones(nD,nT); %include LT as a sample

%Start Simulations

i = 1 ;

index = 10;
disp(' ');
disp('START SIMULATION');
disp(' ');

while i <= sims
   
   %Form randomly relabeled sample
   
   sample = randperm(m) ;   
        
   LT(:,3) = LT(sample,3) ;
   
   %Construct Envelopes
   
   X = space_time_custom_ct(LT,D,T,DIST) ;
   
   diff = X - CDF;
   
   INC = (diff > 0) + .5*(diff == 0); %include half weights for ties.
   
   COUNT = COUNT + INC;
   
   percent = 100*(i/sims);
     
     if sims <= 20
         
         disp(['simulation = ',num2str(i)]);
         
     elseif percent >= index
        
        disp(['percent_completed = ',num2str(index)]);
        
        index = index + 10;
        
     end   
      
   i = i + 1 ;
   
end

%Compute P-values and Significance

PVal = COUNT/(sims + 1);

%Assign output

results.cdf = CDF;

results.pvals = PVal;

%MAKE SCREEN DISPLY

info.fmt = '%12.6f'; %print format
    
%info.cnames = strvcat(num2str(T'));
%info.rnames = strvcat(['Rows ', num2str(D')]);

mat1 = [NaN,T'];
mat2 = [D,PVal];

mat = [mat1;mat2];

disp(' ');
disp('P-VALUE MATRIX');
disp(' ');

mprint_new(mat) %Display P-value Results



