function PVal = k_weighted_loc_perm(L,W,D,sims)

% K_WEIGHTED_LOC_PERM considers a set of point locations, L, with weights, W,
% (like income or household size) and looks for the overall significance of
% spatial concentration of these weights by using (raw) k-functions and
% permutation tests.

% NOTE 1: By convention, low P-Values here correspond to significant
% concentration of weights.

% NOTE 2: use .5 counts for ties

%Written by: TONY E. SMITH, 6/2/11

% INPUTS:
%     (i)   L    = locations 
%     (ii)  W    = location weights
%     (iv)  D    = vector of distance values at which to measure k-values
%                  (ordered from lowest to highest distance)
%     (v)   sims = number of random permutations to use.

% OUTPUTS:  PVal = Matrix of P-Values at each location L and distance in D .

% SCREEN OUTPUT:  A plot of P-Values against distances in D.

% Initial Calculations

b = length(D);

Dmax = D(b);

Dmin = D(1);

n = size(L,1);

Dist = dist_vec(L);

LOCS = cell(n,b);

WT0 = zeros(n,b); % observed weight totals

WTs = zeros(n,b); % simulated weight totals

C = zeros(n,b); % exceedance counts

% Construct LOCS

for i = 1:n
    
    for d = 1:b 
        
        LOCS{i,b} = i; % first add i to each cell
        
    end
    
end

for i = 1:n-1 % now consider all j distinct from i    
     
   for j = i+1:n  
            
       K = n*(i-1) - (i*(i-1)/2) + (j-i); %Counting rule for finding d(i,j) in Dist
   
   	   dist = Dist(K); 
         
      if dist <= Dmax   
          
          if dist <= Dmin
              
              for d = 1:b
                  
                  LOCS{i,d} = union(LOCS{i,d},j); 
                  
                  LOCS{j,d} = union(LOCS{j,d},i); % gives same result if i = j
                  
              end
              
          else
              
              d = b;
            
              while dist <= D(d)

                   LOCS{i,d} = union(LOCS{i,d},j);
                   
                   LOCS{j,d} = union(LOCS{j,d},i);

                   d = d - 1; % d = 1 already done

              end
            
         end %if <= Dmin
         
      end %if <= Dmax 
      
   end % for j
   
end %for i


%Compute WT0

for i = 1:n
    
    for d = 1:b
        
        WT0(i,d) = sum(W(LOCS{i,d}));
        
    end 
    
end


%Start Random Permutations

index = 10 ;

s = 1;

while s <= sims  
           
    R = rand(n,1);
    
    [~,I] = sort(R);  % Train's trick
    
    Ws = W(I); % random permutation of weights
    
    for i = 1:n
    
        for d = 1:b

            WTs(i,d) = sum(Ws(LOCS{i,d}));

        end 
    
    end

   
    Z = (WTs > WT0);
   
    Z0 = (WTs == WT0);
   
    C = C + Z + (.5)*Z0; % Update frequency counts
       
    if 100*(s/sims)>= index
      
      disp(['percent_done = ', num2str(index)]);
      
      index = index + 10;
     
    end
   
   s = s + 1 ;
   
end %while


%Compute p-values 


PVal = C / (sims+1) ; %Small if attraction is strong

