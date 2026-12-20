function pVal = k12_cond_rand(L1,L2,poly,sims,D)

% K12_RAND compares two point populations L1,L2 in region R by sampling  
% a random point in R and comparing its K1-counts, C(h,rand) and selected 
% distances h with the counts, C(h,2), obtained from a randomly sampled point  
% in the L2 pattern. Here we CONDITION on the even that at least one of these 
% counts is positive. This is repeated many times, and the distribution of the 
% difference, C(h,2)-C(h,rand),is estimated.  

%NOTE 1: Positive probability values, Prob[C(h,2)-C(h,rand)]>0, are used to 
%        identify possible %repulsion between these patterns. Hence LOW P-Values  
%        here correspond to significant REPULSION between patterns.

%NOTE 2: By convention, all "ties" are treated neutrally, i.e., add .5 to 
%        rankings rather than 1.


%Written by: TONY E. SMITH, 12/2/01

% INPUTS:
%     (i)   L1   = locations of pop1
%     (ii)  L2   = locations of pop2
%     (iii) poly = boundary file for region R (as in polyform.m)
%     (iv)  sims = number of random samples
%     (v)   D    = vector of distance values at which to measure k12-values.


% OUTPUTS:  PVal = Vector of P-Values at each distance in D .

% SCREEN OUTPUT:  A plot of P-Values against distances in D.

% Initial Calculations

DIST = dist_pairwise(L1,L2);

D1_min = min(min(DIST'));

Dmin = min(D);

if min_D < D1_min %rescale D if necessary
    
    Dmax = max(D);
    
    b = (Dmax - D1_min)/(Dmax - Dmin);
    
    a = (1 - b)*Dmax;
    
    D = a + b*D;
    
end

B = length(D);
n1 = length(L1(:,1));
n2 = length(L2(:,1));

Z = polyform(poly);

C2 = zeros(B,1);

Crand = zeros(B,1);

Diff = zeros(B,sims); 

%s = 123456; %set initial seed

index = 10;

for k = 1:sims
   
   %randomly draw a point from L1
   
   list = randperm(n1);
   
   i = list(1);
   
   pt1 = L1(i,:);
   
   % compute K2-values   

	C2 = k12_rand_count(pt1,L2,n2,D);
   
   %***********************
   
   %STOP HERE
   
%    Note: (i) we now check to see which counts are zero. 
%    
%          (ii) For each zero count, we want to sample pt_rnd so that
%               counts to pt_rnd are positive. 
%               
%               So choose L2 point, x2, at random and choose pt_rand inside h-circle
%               about x2. Otherwise, just choose pt_rand at random in R.
%     
%*******************************************************   
   % randomly draw point from R
   
   pt2 = rand_point(poly,Z);   
   
   % compute K2-values   

	Crand = k12_rand_count(pt2,L2,n2,D);

	%Form difference

	Diff(:,k) = (C2 - Crand)';


    if 100*(k/sims)>= index
      
      percent_done = index
      
      index = index + 10;
      
   end  

end %for

Pos_Count = (Diff > 0);

Zero_Count = (Diff == 0);

pVal = sum(Pos_Count'+.5*Zero_Count')/sims;


%SCREEN OUTPUT: Plot of PVal against D

plot(D,pVal,'k.','MarkerSize',20);

hold on;

plot(D,pVal,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('P-Value','Fontsize',12, 'FontWeight', 'bold');

