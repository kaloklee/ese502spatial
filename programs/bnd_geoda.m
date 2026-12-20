function X0 = bnd_geoda(X)

% BND_GEODA takes Type 1 boundary output from GEODA and closes polygons to
% put them in MATLAB format.

% Written by T.E.Smith, 4/15/2013

% INPUT: Type 1 text boundary file from GEODA

% OUPUT: X0 = (n:2) matrix describing boundaries of k polygons in the form:
%
%          [1   n1
%           x11 y11 
%           x12 y12
%           .
%           .
%           x11 y11
%           2   n2
%           x21 x22
%           .
%           .
%           .
%           k   nk
%           xk1 yk1
%           .
%           .
%           xk1 yk1]


n = length(X(:,1)) ;


% Count polygons and make list

j = 2 ;

kk = 0 ; % Polygon counter

while j < n
   
   k1 = j ; % first point in poly
             
   k2 = X(j-1,2) + (j-1) ; % last point in poly  
     
   kk = kk + 1 ;        
        
   j = X(j-1,2) + (j+1) ; % set new j value
   
          
end

% At this point kk = number of polygons

Z = zeros(kk,2);

i = 1 ;

j = 2 ;

while j < n
   
   Z(i,1) = j ;
   
   Z(i,2) = X(j-1,2)+ (j-1) ;   
     
   j = X(j-1,2) + (j+1) ;
   
   i = i + 1 ;
   
end


% At this point, Z, lists first and last element of each polygon

% Now make X0

k = size(Z,1);  % number of polygons

X0 = [];

for i = 1:k
    
    j = Z(i,1);  % j = start of poly
    
    h = Z(i,2);  %  h = end of poly
    
    len = (h - j) + 2; % desired length of poly
    
    X0 = [X0; [i len]]; % add label row
    
    X0 = [X0; X(j:h,:)]; % add current poly
        
    X0 = [X0; X(j,:)]; % close poly
        
end

    
    