
function C = k12_rand_count(pt,L,n,D)

% This program computes k12-counts for k12_rand_plot

% Written by: TONY E. SMITH, 2/20/04

% INPUTS:
%     (i)   pt = location,(x,y), of selected point
%     (ii)  L  = target pattern L
%     (iii) n  = size of L
%     (1v)  D  = vector of distance values (ordered low to high)

% OUTPUTS: DAT = (D x 1) vector of k2-counts


%Compute pairwise distances


Dist = zeros(1,n) ; %Matrix of loc-dist pairs


   
   for j = 1:n      
     
      Dist(j) = sqrt((pt(1) - L(j,1))^2 + ...
         (pt(2) - L(j,2))^2);            
            
   end   
      
      

%Count point frequencies

B = length(D);

C = zeros(B,1) ;

Dmax = D(B); %maximum relevant distance

Dmin = D(1); %minimum relevant distance

for j = 1:n
  
  dist = Dist(j);  
  
  if dist <= Dmax
     
     if dist <= Dmin %j in all rings
        
        C(1) = C(1) + 1;
        
     else
        
        b = B;
        
        while D(b) >= dist
           
           C(b) = C(b) + 1;
           
           b = b-1; %b = 1 already done
           
        end
        
     end %if <= Dmin
     
  end %if <= Dmax 
  
end % for j




   

   
       
