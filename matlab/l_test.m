% This program computes empirical variograms.
% It requires AREA, a , to be given along with 
% a data file containing loacations: loc(i) (Xi, Yi) 

a = 325844 ;  % area input

[m,n] = size(loc); %loc = data matrix

i = 1;

D = zeros(m*(m-1)/2, 4) ;

% Start procedure.

i = 1 ;

k = 1 ;  %counter for D.

Dmax = 0 ;

while i < m
   
   j = i + 1 ;
   
   while j <= m
      
      D(k,3) = i ;
      
      D(k,4) = j ;
      
      D(k,1) = norm(loc(i,:) - loc(j,:));
      
      if D(k,1) > Dmax 
         
         Dmax = D(k,3);
         
      end
      
      j = j + 1 ;
      
      k = k + 1 ;
      
   end
   
   i = i + 1 ;
   
end

[m,n] = size(D) ;

D = sortrows(D) ;

%Count distinct distance values

i = 2 ;

ind = 1 ;

while i <= m 
   
   if D(i,1) > D(i-1,1)   
      
      ind = ind + 1 ;      
      
   end
   
   i = i + 1 ;
   
end

%Create final list

DD = zeros(ind,2) ;

DD(1,1) = 2 ;
DD(1,2) = D(1,1) ; 

i = 2;

ind = 1 ;

while i <= m
   
   if D(i,1) > D(i-1,1) 
      
      ind = ind + 1 ; 
      
      DD(ind,1) = DD(ind - 1,1) + 2 ; %includes ij and ji
      
      DD(ind,2) = D(i,1) ;
      
   else
      
      DD(ind,1) = DD(ind,1) + 1 ;
      
   end
   
   i = i + 1 ;
   
end

   


