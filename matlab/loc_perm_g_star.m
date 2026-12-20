function OUT = loc_perm_g_star(z,W,n)

%This version speeds up things a bit by only looking at G*

%LOC_PERM2 extends loc_perm 1 by performing random-permutation
%tests of local G and G* stats at EACH location, where (G*)i is 
%defined to be
%
%     (G*)i = (W(i,:)*z)/(U'*z)
%
%for ANY nonnegative weight matrix (usually with nonzero 
%diagonal elements). G is then defined to be the same 
%expression with diagonal element removed from W.

%INPUTS: (i)    z = Nx1 vector of data values for test
%        (ii)   W = NxN weight matrix of spatial relations 
%        (iii)  n = number of simulations to be run
%
%OUTPUTS: OUT  = Nx2 matrix with the value and significance
%                level (G*i,Pi) of Gi at each location i = 1:N.
%               (example: Pi = .1 implies that there 
%                is only a 10% chance of realizing a 
%                Gi value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)
%         
N = length(z);

K = zeros(N,2) ;

%G = zeros(N,2) ;

GG = zeros(N,2) ;

M = zeros(n,1) ;

W = sparse(W); %use sparse form

%Compute Gi and (G*)i(= GGi)

%W0 = W - diag( diag( W ) ) ; %This removes diagonals

sum_z = sum(z);

%G(:,1) = (W0*z)/sum_z;

GG(:,1) = (W*z)/sum_z;

K = GG(:,1);


%Compute test values

for i = 1:N
   
   %Compute data vector for location i   
          
    if i == 1
       
       zz = z(2:N) ;
       
    elseif i == N
       
       zz = z(1:N-1) ; 
       
    else
       
       zz(1:i-1) = z(1:i-1);

       zz(i:N-1) = z(i+1:N) ;
        
    end
     
    
    %Compute permutations
   
    for k = 1:n
       
        % P = randperm(N-1); %MatLab Routine        
        
       L0 = rand(N-1,1);

       [~,P] = sort(L0);  % Train's trick
        
        %Compute new data vector
        
        v = zz(P) ;
        
        zi = zeros(N,1) ;
        
        zi(i) = z(i) ;
        
        if i == 1
           
           zi(2:N) = v ;
       
    	  elseif i == N
       
       	  zi(1:N-1) = v ; 
       
    	  else
       
           zi(1:i-1) = v(1:i-1);

           zi(i+1:N) = v(i:N-1) ;
        
        end
     
        
        %Compute G and G* (= GG)

         sum_zi = sum(zi);

		  GGi = (W(i,:)*zi)/sum_zi ;

		  %Gi = (W0(i,:)*zi)/sum_zi ;
          
          %Gi = GGi - W(i,i)*zi(i)/sum_zi; %subtract diagonal  
      
   	    M(k) =  GGi ;
   
    end %end permutations     
    
    
   %Rank test values for Gi and GGi

   
	
        
        I1 = sum(M(:) > K(i)); %number bigger than K(i)
            
        I0 = sum(M(:) == K(i)); %number equal to K(i);
        
        above = I1 + (I0/2);
     
     	prob = (above + 1)/(n+1);
        
        GG(i,2) = prob ;
        
        		
     
	disp(['loc = ',num2str(i)]);  %screen record
     
end %end i-loop


%Prepare Output

%OUT{1} = G ;

OUT = GG ;





