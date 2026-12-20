function pVal = k12_rand_shift(L1,L2,poly,sims,D)

%This tests K12_shift vs K12_rand in a box setting

%%K12_RAND compares two point populations L1,L2 in region R by sampling a 
%random point in R and comparing its K1-counts, C(h,rand) and selected distances
%h with the counts, C(h,2), obtained from a randomly sampled point in the L2 pattern. 
%This is repeated many times, and the distribution of the difference, C(h,2)-C(h,rand),
%is estimated. Probability values, Prob[C(h,2)-C(h,rand)]>0, are then obtained, and used to 
%identify possible attraction and/or repulsion between these patterns.(By convention, 
%low P-Values here correspond to significant REPULSION between patterns.)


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

B = length(D);
n1 = length(L1(:,1));
n2 = length(L2(:,1));

LL2 = zeros(n2,1);

Z = polyform(poly);

C2 = zeros(B,1);

Crand = zeros(B,1);

Diff = zeros(B,sims); 

s = round(rand(1)*1234560); %set initial seed

len = max(poly(2:6,1)) - min(poly(2:6,1));
hgt = max(poly(2:6,2)) - min(poly(2:6,2));


for k = 1:sims
   
   %randomly shift L2
   
 	sx = (2*len)*rand(1) - len; %x-shift

	sy = (2*hgt)*rand(1) - hgt; %y-shift

	LL2(:,1) = mod(L2(:,1) + sx,len); %x-wrap

	LL2(:,2) = mod(L2(:,2) + sy,hgt); %y-wrap  


%Compute pairwise distances

D12 = zeros(n1,n2) ; %Matrix of loc-dist pairs

for i = 1:n1
   
   for j = 1:n2      
     
      D12(i,j) = sqrt((L1(i,1) - LL2(j,1))^2 + ...
         (L1(i,2) - LL2(j,2))^2);            
            
   end   
      
end


%Count point frequencies

%Mix Populations

if rand(1) <= n1/(n1+n2);

   %randomly draw a point from L1
   
   list = randperm(n1);
   
   i = list(1);
   
   pt = L1(i,:);
   
   % compute K2-values   

	C2 = k12_rand_count(pt,LL2,n2,D);
   
   % randomly draw point from R
   
   pt = rand_point(poly,Z);   
   
   % compute K2-values   

	Crand = k12_rand_count(pt,LL2,n2,D);

	%Form difference

	Diff(:,k) = (C2 - Crand)';

else
   
   %randomly draw a point from LL2
   
   list = randperm(n2);
   
   i = list(1);
   
   pt = LL2(i,:);
   
   % compute K2-values   

	C1 = k12_rand_count(pt,L1,n1,D);
   
   % randomly draw point from R
   
   pt = rand_point(poly,Z);   
   
   % compute K2-values   

	Crand = k12_rand_count(pt,L1,n1,D);

	%Form difference

	Diff(:,k) = (C1 - Crand)';

end %if

end %for

Pos_Count = Diff > 0;

pVal = sum(Pos_Count')/sims;


%SCREEN OUTPUT: Plot of PVal against D

plot(D,pVal,'k.','MarkerSize',20);

hold on;

plot(D,pVal,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('P-Value','Fontsize',12, 'FontWeight', 'bold');

