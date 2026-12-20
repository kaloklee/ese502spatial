function pVal = k12_rand_plot(L1,L2,poly,sims,D,s);

% K12_RAND_PLOT compares two point populations L1,L2 in region, poly, by comparing 
% differences in the K2-counts, d0(h) = C(h,r0)-C(h,r1), for a pair of randomly
% samples points, r0 and r1, from poly at selected distances D = {h} with corresponding
% K2-count differences, d1(h) = C(h,s1)-C(h,r), between a randomly sampled point, s1,
% in pattern L1 and another randomly sampled point, r, from poly. It is then determined
% whether d1 is positive significantly more often than d0. For a sample of n such points,
% (r0,r1,s1,r), let m0(h) = #{d0 > 0} and m2(h) = #{d1 > 0}. We continue to sample (increase
% n) until m0(h) > 10 for all h in D. (This is the Normal approximation to the Binomial 
% under the assumption that p0(h) = m0(h)/n is the true probability.) We then test the 
% hypothesis that p1(h) > p0(h), under this Normal approximation, where p1(h) is estimated 
% by m1(h)/n.

%NOTE 1: Positive differences, p1(h) - p0(h) > 0, are used to 
%        identify possible attraction between these patterns. Hence LOW P-Values  
%        here correspond to significant ATTRACTION between patterns, and
%        HIGH P-values correspond to significant REPULSION between
%        patterns.
%
%NOTE 2: It is assumed that min(D) has been chosen large enough so that L1 is 
%        within min(D) of L2. [Use dist_maxmin.m]


%Written by: TONY E. SMITH, 2/20/04

% INPUTS:
%     (i)   L1   = locations of pop1
%     (ii)  L2   = locations of pop2
%     (iii) poly = boundary file for region R (as in polyform.m)
%     (iv)  sims = number of random samples
%     (v)   D    = vector of distance values at which to measure k12-values.




% OUTPUTS:  PVal = Vector of P-Values at each distance in D .

% SCREEN OUTPUT:  A plot of P-Values against distances in D.

% Initial Calculations

k = length(D);

n1 = length(L1(:,1));
n2 = length(L2(:,1));

Z = polyform(poly);

C = zeros(k,1);       %Counts C(h,r)  

C0 = zeros(k,1);      %Counts C(h,r0)

C2 = zeros(k,1);      %Counts C(h,r1)

M0 = zeros(k,1); 

M1 = zeros(k,1);

% Compute Initial Seed

if nargin == 5
   
   s = 23311;   %forest seed (default)   
    
   %s = 26988    ; %myrtles seed (good for both n=999 and n=9999)
   
elseif s == 1
   
   s = round(100000*rand(1))
   
else
   
   s = s;
   
end


rand('seed',s);


index = 10;

for n = 1:sims    
        
    %draw random point from L1
     
    row = ceil(n1*rand(1,1));  %random integer in 1:n1
    
    s1 = L1(row,:);
   
    % compute K2-values   

    Cs1 = k12_rand_count(s1,L2,n2,D);
   
    % draw random point, r, from poly
   
    r = rand_point(poly,Z);   
   
    % compute K2-values   

	Cr = k12_rand_count(r,L2,n2,D);	
	     
    % draw random point, r0, from poly
   
    r0 = rand_point(poly,Z);   
   
    % compute K2-values   

	Cr0 = k12_rand_count(r0,L2,n2,D);	
    
    % draw random point, r1, from poly
   
    r1 = rand_point(poly,Z);   
   
    % compute K2-values   

	Cr1 = k12_rand_count(r1,L2,n2,D);	
    
    %Define counts	
	    
    M0 = M0 + (Cr0 > Cr1);
    
    M1 = M1 + (Cs1 > Cr);
	
	if 100*(n/sims)>= index
      
      percent_done = index
      
      index = index + 10;
     
    end    
       
    
end %for

% Construct P-Values

p0 = M0/n;

p1 = M1/n;

p = (M0 + M1)/(2*n);

PVal = zeros(k,1);

for i = 1:k
    
    sig = sqrt(p(i)*(1-p(i))*(2/n));  %pooled std dev under Ho
    
    z = (p1(i) - p0(i))/sig;  %z to use in cdf
    
    PVal(i) = normcdf(-z);
    
end
  

%SCREEN OUTPUT: Plot of PVal against D

disp(' ');
disp(['SEED USED = ',num2str(s)]);
disp(' ');

disp(['NUMBER OF SIMULATIONS = ',num2str(n)]);

if min(M0) < 10
    
    disp(' ');
    disp('More simulations needed for Normal Approximation');
    disp(' ');
    
    event_frequencies = M0
    
end


plot(D,PVal,'k.','MarkerSize',20);

hold on;

plot(D,PVal,'k-','LineWidth',2);

hold on;

SIG = .05*ones(length(D),1);

plot(D,SIG,'r--');

plot(D,1-SIG,'r--');

xlabel('Radius','Fontsize',12, 'FontWeight', 'bold');

ylabel('attraction                   P-Value                    repulsion',...
   'Fontsize',12, 'FontWeight', 'bold');


