function PVal = k12_shift_old(L1,L2,xmin,xmax,ymin,ymax,sims,D,s)

%K12_SHIFT compares two point populations L1,L2 in a (len x hgt) box by simulating 
%many random shifts of L2 (with L1 fixed) and computing K12-values for a range D of
%distance values. P-values are then computed, reflect significant attraction and/or 
%repulsion between these patterns.

%NOTE 1: By convention, low P-Values here correspond to significant ATTRACTION between 
%        patterns.
%NOTE 2: Ties are treated neutrally, adding .5 rather 1 to rankings.

%Written by: TONY E. SMITH, 12/2/01

% INPUTS:
%     (i)   L1,L2  = locations,(xi,yi), of pops 1 and 2
%     (ii)  n1,n2  = sizes of pops 1 and 2
%     (iii) xmin,xmax,ymin,ymax = box limits
%     (iv)   sims = number of simulations
%     (v)   D  = vector of distance values (ordered low to high)
%     (vi)  s  = random seed
%     
% OUTPUTS:  PVal = Vector of P-Values at each distance in D .

% SCREEN OUTPUT:  A plot of P-Values against distances in D.

% Initial Calculations

%mbintscalar(sims);
B = length(D);
n1 = length(L1(:,1));
n2 = length(L2(:,1));

%COMPUTE COUNTS for Pop1


%Compute pairwise distances

D12 = zeros(n1,n2) ; %Matrix of loc-dist pairs

for i = 1:n1
   
   for j = 1:n2      
     
      D12(i,j) = sqrt((L1(i,1) - L2(j,1))^2 + ...
         (L1(i,2) - L2(j,2))^2);            
            
   end   
      
end

%Count point frequencies

%D12_min = min(min(D12))

%D12_max = max(max(D12))


B = length(D);

C = zeros(n1,B) ;

Dmax = D(B); %maximum relevant distance

%mbrealscalar(Dmax);

Dmin = D(1); %minimum relevant distance

%mbrealscalar(Dmin);


for i = 1:n1
   
   for j = 1:n2
      
      dist = D12(i,j);
      
      %mbrealscalar(dist);
      
      if dist <= Dmax
         
         if dist <= Dmin %j in all rings
            
            C(i,:) = C(i,:) + 1;
            
         else
            
            b = B;
            
            while D(b) >= dist
               
               C(i,b) = C(i,b) + 1;
               
               b = b -1; %b = 1 already done
               
            end
            
         end %if <= Dmin
         
      end %if <= Dmax 
      
   end % for j
   
end %for i


%Compute Output

C0 = sum(C) ; %sum columns of C to get total counts


count = zeros(1,B);

%Start Simulations

rand('seed',s);

i = 1 ;

index = 10 ;

while i <= sims   
      
   C = k12_shift_count_old(L1,L2,n1,n2,xmin,xmax,ymin,ymax,D);
        
   inc = zeros(1,B);
   
   for j = 1:B
      
      if C(j) > C0(j)
         
         inc(j) = 1;
         
      elseif C(j) == C0(j)
            
         inc(j) = .5;
            
      else  
         
         inc(j) = 0;
         
      end
      
   end
   
   
   count = count + inc; 
   
   
    if 100*(i/sims)>= index
      
      disp(['percent_done = ', num2str(index)]);
      
      index = index + 10;
     
    end

   
   i = i + 1 ;
   
end %while


%Compute p-values 

u = ones(1,B);

PVal = count ./ ((sims+1)*u) ; %Small if attraction is strong 

