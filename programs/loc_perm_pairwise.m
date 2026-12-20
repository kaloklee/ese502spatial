function G = loc_perm_pairwise(z,W,N)

% LOC_PERM_PAIRWISE is an extension of LOC_PERM2 that allows the reference 
% locations, i, to be different from the z-location, j. If there are n1 locations,
% i ,and n2 locations, j, then the relevant weight matrix, W, is an n1 x n2 matrix
% with row normalized accessibility weight from each i to all j. Here we need not
% distingish G and G*. So for the present case, Gi is of the form 
% 
%     Gi = (W(i,:)*z)/sum(z)

%Written by: TONY E. SMITH, 5/1/06

%INPUTS: (i)    z = n2x1 vector of data values for test
%        (ii)   W = n1xn2 weight matrix of spatial relations 
%        (iii)  N = number of simulations to be run
%
%OUTPUTS:    G  = n1x2 matrix with the value and significance
%                level (Gi,Pi) of Gi at each location i = 1:N.
%               (example: Pi = .1 implies that there 
%                is only a 10% chance of realizing a 
%                Gi value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)


[n1,n2] = size(W);

G = zeros(n1,2) ;

GG = zeros(n2,1) ;

W = sparse(W); %use sparse form

%Compute Gi 

sum_z = sum(z);

G(:,1) = (W*z)/sum_z;

%Compute test values

for i = 1:n1
            
    %Compute permutations
   
    for k = 1:N
       
        % P = randperm(n2); %MatLab Routine        
         
        L0 = rand(n2,1);

        [~,P] = sort(L0);  % Train's trick
        
        %Compute new data vector
        
        v = z(P) ;
        
        %Compute Gi

        GG(k) = (W(i,:)*v)/sum_z ;		
   
    end %end permutations     
        
    %Rank test for Gi     
	
    I0 = (GG == G(i,1));    
    
    I1 = (GG > G(i,1));
    
    Ri = sum(I1) + (.5)*sum(I0);
    
    Pi = Ri/(N + 1);
    
    G(i,2) = Pi;   
         
	disp(['loc = ',num2str(i)]);  %screen record
     
end %end i-loop







