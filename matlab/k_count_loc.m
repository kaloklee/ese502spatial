function [PVal,C0] = k_count_loc(loc,sims,D,M,poly)


% K_COUNT_LOC computes the raw K-function at each point in the pattern,
% loc, for a range of distances, D, and allows tests of nonhomogeneous CSR
% hypotheses by including a set of polygons, poly, with reference measure,
% M. 
%
% (1) The vector of distance values, D, must be prespecified 
% (2) The output is a matrix of P-values at each pattern point and each 
%     distance value under the 'Randomness Hypothesis' with respect to the 
%     reference measure.[The P-Value here is the chance of getting a count
%     at least as large as the observed count under the Randomness
%     Hypothesis.]

%Written by: TONY E. SMITH, 5/11/99 [modified 12/12/07]

%Programs Called: count_loc.m, polyform.m, rand_loc.m
%
% INPUTS:
%     (i)   loc  = population location file [loc(i)=(Xi, Yi),i=1:N]
%     (ii)  sims = number of simulations
%     (iii)  D   = set of distance values (in ASCENDING order)
%     (iv)   M   = k-vector of measure values for each of k polygons
%     (v)   poly = matrix describing boundaries of k polygons in the form:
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

% DATA OUTPUTS: PVal = (nxb)-matrix of P-Values, where b is the number of
%                       distances specified, and where each PVal(i,k) is the
%                       the P-value under the null hypothesis at reference 
%                       point i and distance k.
%
%                 C0 = Matrix of point counts at each distance

%Compiling assertions

%mbintscalar(sims);

% VARIABLE LIST

% s,N,n,b,k,C0,Z,u,M,P,F,Num,
% out,x,Freq,LL,CDF,d,inc,D0

%Initialize values

%s = 23311 ; %random seed

N = length(loc(:,1)) ; % number of locations

b = length(D) ;  %nunmber of distance values specified

k = length(M) ; % number of polygons



stage1 = 'Construct Initial Counts for given points in loc'

C0 = count_loc(loc,loc,D); % Set ref = loc 

C0 = C0 - 1; %Subtract self-reference in each case.


stage2 = 'Construct Polygon Sampling Distribution'

Z = polyform(poly) ;

u = ones(1,k);

m = u*M ;

P = M/m ;

% Form cdf

F = zeros(k,1);

F(1) = P(1) ;

i = 2 ;

while i <= k
   
   F(i) = P(i) + F(i-1) ;
   
   i = i + 1;
   
end


%Compute Sample Counts plus P-Values

FREQ = zeros(N,b) ;

i = 1 ;

stage = 'Begin Simulations'

while i <= sims
   
   % Construct Polygon Sample Numbers
   % NOTE: In this version there are only (N-1) OTHER points to be sampled. 

	Num = zeros(k,1) ;

	ctr = 1 ;

	while ctr <= N-1;  % Distribute N-1 points among polygons
   
   	x = rand(1,1) ;
        
   	j = 1 ;
   
   	% Locate Polygon Interval containing x
   
   	while j <= k
      
      	if x <= F(j)
         
         	Num(j) = Num(j) + 1 ;
         
         	break
         
      	end
      
      	j = j + 1 ;
      
   	end
   
   	ctr = ctr + 1 ;
   
	end
  
   
   %Form random point sample
   
   LL = rand_loc(poly,Z,Num) ;        
      
   %Construct Cumulative Counts
   
   C = count_loc(LL,loc,D) ;
   
   Freq = zeros(N,b);
   
   for j = 1:N
      
      for kk = 1:b
         
         if C(j,kk) >= C0(j,kk)
         
            Freq(j,kk) = Freq(j,kk) + 1;            
                    
         end       
         
         
      end   
   
   end
   
   FREQ = FREQ + Freq;
   
   disp(['simulation = ',num2str(i)]);
   
   i = i + 1;
   
end

PVal = (1 + FREQ) ./(sims + 1) ; % If FREQ = zero then Pval = 1/(sims + 1).

