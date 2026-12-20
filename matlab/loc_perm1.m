function OUT = loc_perm1(z,W,n,i)

%LOC_PERM1 performs a random-permutation test of local G and 
%G* stats for a selected location. Here (G*)i is defined 
%to be
%
%     (G*)i = (W(i,:)*z)/(U'*z)
%
%for ANY nonnegative weight matrix (usually with nonzero 
%diagonal elements). Gi is then defined to be the same 
%expression with diagonal element removed from W.

%INPUTS: (i)    z = Nx1 vector of data values for test
%        (ii)   W = NxN weight matrix of spatial relations 
%        (iii)  n = number of simulations to be run
%        (iv)   i = row number of location
%
%OUTPUTS: OUT(1,:) = value and significance level of Gi.
%               (example: OUT = .1 implies that there 
%                is only a 10% chance of realizing a 
%                G value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)
%         OUT(2,:) = same for (G*)i.

N = length(z);

U = ones(N,1) ;

M = zeros(n,2) ;

OUT = zeros(2,2) ;

%Compute Gi and (G*)i(= GGi)


GGi = (W(i,:)*z)/(U'*z) ;

W0 = W - diag( diag( W ) ) ; %This removes diagonals

Gi = (W0(i,:)*z)/(U'*z) ;

OUT(1,1) = Gi ;

OUT(2,1) = GGi ;


%Compute test values

for k = 1:n
   
   %Compute random permutation of locations
   
   % P = randperm(N); %MatLab routine
   
   L0 = rand(N,1);

   [~,P] = sort(L0);  % Train's trick
   
   %Now switch rows to leave position i unchanged.
   
   row = (P == i); 
   
   P(row) = P(i);
   
   P(i) = i;
   
  %Compute G and G* (= GG)


	GGi = (W(i,:)*z(P))/(U'*z(P)) ;

	Gi = (W0(i,:)*z(P))/(U'*z(P)) ;
   
      
   M(k,:) = [Gi,GGi] ;
   
end


%Rank test values for Gi and GGi

for j=1:2 
   
   v = - sort(-M(:,j)); %Sorts in descending order

	del = 1 ;

	k = 1 ;
   
   prob = 0 ;
	
	while del > 0
   
   	if k == n+1
      
      	prob = 1;
      
      	del = 0;
      
   	elseif (OUT(j,1) < v(k))
      
         k = k+1;
         
      elseif (OUT(j,1) == v(k)) %Treat Ties here
         
         I0 = k;
         
         index = 1;
         
         while index > 0 %Determine Rank
            
            k = k+1;
            
            if k == n
               
               I1 = n;
               
               index = 0;
               
            elseif (OUT(j,1) == v(k))
                              
               I1 = k;
               
            else %Must now have OUT(j,1) > v(k) 
               
               I1 = k;
               
               index = 0;
               
            end            
                                               
         end %end while
         
         rank = (I0 + I1)/2; %Define Rank
            
         prob = rank/(n+1);
         
         del = 0;
                  
      else 
         
         prob = k/(n+1);  %No Ties
         
         del = 0;
         
      end %end rank procedure 
      
   end %end while

	OUT(j,2) = prob ;
   
end %end for
