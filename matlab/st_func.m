
function LL = st_func(a,dat)

% This is a Space-Time L function.
% It requires AREA, a , to be given along with 
% a data file containing loacations and times: dat(i) (Xi, Yi, Ti). 

[m,n] = size(dat);

loc =  dat(:,1:2) ;
tim =  dat(:,3)   ;


i = 1;

DT = zeros(m*(m-1)/2,2) ;

% Start procedure.

i = 1 ;

k = 1 ;  %counter for DT.

Dmax = 0 ;
Tmax = 0 ;

while i < m
   
   j = i + 1 ;
   
   while j <= m
      
      DT(k,1) = norm(loc(i,:) - loc(j,:));
      
      DT(k,2) = abs(tim(i) - tim(j));
           
      
      if DT(k,1) > Dmax 
         
         Dmax = DT(k,1);
         
      end
      
      if DT(k,2) > Tmax 
         
         Tmax = DT(k,2);
         
      end
      
      j = j + 1 ;
      
      k = k + 1 ;
      
   end
   
   i = i + 1 ;
   
end


% OK TO HERE !


[M,n] = size(DT) ;

DT = sortrows(DT) ; %reorders DT by distances

%Count distinct distance values

i = 2 ;

ind = 1 ;

while i <= M 
   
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

while i <= M
   
   if D(i,1) > D(i-1,1) 
      
      ind = ind + 1 ; 
      
      DD(ind,1) = DD(ind - 1,1) + 2 ; %includes ij and ji
      
      DD(ind,2) = D(i,1) ;
      
   else
      
      DD(ind,1) = DD(ind,1) + 1 ;
      
   end
   
   i = i + 1 ;
   
end

%Compute K

K = (a/(m^2)) * DD(:,1) ; 

%Compute LL

L = sqrt(K/pi) - DD(:,2) ;

LL = zeros(M,2) ;

LL(:,1) = L ;

LL(:,2) = DD(:,2) ;

