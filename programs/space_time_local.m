function F = space_time_local(LT,D,T,DIST)

%SPACE_TIME computes CDF's for space and time

%Written by: TONY E. SMITH, 2/22/05
%
%INPUTS:
%        (i)    LT = (N x 3)-matrix of N loc-times (Xi,Yi,Ti)
%        (ii)    D = (nD x 1)-vector of nD distance values
%        (iii)   T = (nT x 1)-vector of nT time values
%        (iv) DIST = (N x N)-matrix of pairwise distances
%
%OUTPUT: F = (nD x nT x N) array of frequency counts

N = size(LT,1) ;

nD = length(D);

nT = length(T);


%Compute pairwise times

TIME = zeros(N) ; %Matrix of loc-time pairs

i = 1;

while i < N
   
   j = i + 1 ;
   
   while j <= N
         
      TIME(i,j) = abs(LT(i,3) - LT(j,3)) ; 
      
      TIME(j,i) = TIME(i,j);
                
      j = j + 1 ;      
           
   end
   
   i = i + 1; 
   
end

%Count point frequencies

F = zeros(nD,nT,N) ;

M = size(DIST,1) ;

k = 1 ;

Dmax = max(max(DIST)) ;

Tmax = max(max(TIME)) ;

i = 1;

while i < N    
    
    j = i + 1;

	while j <= N 
       
       I_D = zeros(nD,1);
       
       II = find(D >= DIST(i,j));
       
       I_D(II) = 1;
       
       I_T = zeros(nT,1);
       
       II = find(T >= TIME(i,j));
       
       I_T(II) = 1; 
       
       I = I_D*(I_T)';     
        
       F(:,:,i) = F(:,:,i) + I;
       
       F(:,:,j) = F(:,:,j) + I;
       
       j = j + 1;
       
	end
    
    i = i + 1;
    
end
	

