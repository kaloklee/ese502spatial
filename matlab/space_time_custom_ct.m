function CDF = space_time_custom_ct(LT,D,T,DIST)

%SPACE_TIME_CUSTOM_CT computes CDF's for SPACE_TIME_CUSTOM_PVALS

%Written by: TONY E. SMITH, 3/2/05
%
%INPUTS:
%       (i)   LT = array of loc-times (Xi,Yi,Ti)
%       (ii)  D = distance array
%       (iii) T = time array
%       (iv)  DIST = matrix of pairwise distances
%
%OUTPUT: CDF = (sxt) matrix of CDF values

[m,n] = size(LT) ;

%Compute pairwise times

TIME = zeros(m*(m-1)/2,1) ; %Matrix of loc-time pairs

i = 1 ;

k = 1 ;  %counter for D.


while i < m
   
   j = i + 1 ;
   
   while j <= m
         
      TIME(k,1) = abs(LT(i,3) - LT(j,3)) ; 
                
      j = j + 1 ;
      
      k = k + 1 ;
      
   end
   
   i = i + 1; 
   
end

%Count point frequencies

nD = length(D);

nT = length(T);

F = zeros(nD,nT) ;

M = size(DIST,1) ;

k = 1 ;

Dmax = max(D);

Tmax = max(T);

while k <= M 
    
       if (DIST(k,1) <= Dmax)&(TIME(k,1) <= Tmax)
    
           I_D = zeros(nD,1);
           
           II = find(D >= DIST(k,1));
           
           I_D(II) = 1;
           
           I_T = zeros(nT,1);
           
           II = find(T >= TIME(k,1));
           
           I_T(II) = 1; 
           
           I = I_D*(I_T)';     
            
           F = F + 2*I; %count ij and ji           
           
       end
       
       k = k + 1;
           
	end

%Construct CDF

CDF = F/M ;  %normalize
