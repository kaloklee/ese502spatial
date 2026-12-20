
function C = count_loc_weighted(L,W,D)

% COUNT_LOC_WEIGHTED.M computes local K-Functions for k_wighted_loc_perm.m

% Written by: TONY E. SMITH, 6/3/11

% INPUTS:
%     (i)   L  = file of point locations (xi,yi), i=1:n
%	  (ii)  W  = file of location weights
%     (iii) D    = vector of specified distance values
%
% OUTPUTS: C = (n:b) vector containing Point Counts

% Initialize values

n = length(W) ; %number of points

b = length(D); %number of distance values specified

C = zeros(n,b) ; %Matrix of counts

ub = ones(b,1);

Dmax = D(b) ; %Maximum distance value

% Start

for i = 1:n
   
   % Compute distances from i to loc points
   
   Tot = zeros(1,b) ; %Vector of total weights
   
   for j = 1:n
      
      Dist = sqrt((L(i,1) - L(j,1))^2 + ...
         (L(i,2) - loc(j,2))^2); 
      
      %Add to point frequencies      
            
      if Dist <= Dmax  %ignores distances larger than max in D
         
         for k = 1:b           
            
                      
            if Dist <= D(k)
               
               Freq(k) = Freq(k) + 1 ; %adds to frequency count
               
               break
               
            end
            
         end         
         
      end  %end frequency count for ref point i    
               
   end
                  
   
   %Construct Cumulative Frequencies

	
   for k = 1:b-1
      
      Freq(k + 1) = Freq(k + 1) + Freq(k) ;
      
   end
   
   C(i,:) = Freq ;
   
end



