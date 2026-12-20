function CDF = space_time_ct(LT,s,t,DIST)

%SPACE_TIME_CT computes CDF's for space and time

%Written by: TONY E. SMITH, 2/7/05
%
%INPUTS:
%       (i)   LT = array of loc-times (Xi,Yi,Ti)
%       (ii)  s = size of distance array
%       (iii) t = size of time array
%       (iv)  DIST = matrix of pairwise distances
%                    with rows (dij,i ,j)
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

F = zeros(s,t) ;

[M,n] = size(DIST) ;

k = 1 ;

Dmax = max(DIST(:,1)) ;

Tmax = max(TIME(:,1)) ; % max time difference

while k <= M 
   
   if (DIST(k,1) <= Dmax/2)&(TIME(k,1) <= Tmax/2)
      
      i = max([1 ceil(s * (DIST(k,1)/(Dmax/2)))]) ;  %allows 0 dist
      
      j = max([1 ceil(t * (TIME(k,1)/(Tmax/2)))]) ;  %allows 0 time      
     
      F(i,j) = F(i,j) + 2 ; %we add 2 for each point pair     
          
   end
   
   k = k + 1 ;
   
end

%Construct CDF

CDF  = zeros(s,t) ;

CDF1 = zeros(s,t) ;

CDF1(:,1) = F(:,1) ;

%First Pass

for j = 2:s
    
    CDF1(:,j) = CDF1(:,j-1) + F(:,j) ;
    
end   
   
%Second Pass

CDF(1,:) = CDF1(1,:) ;

for i = 2:s
    
    CDF(i,:) = CDF(i-1,:) + CDF1(i,:) ; 
    
end      

CDF = CDF/(m * (m - 1)) ;  %normalize
