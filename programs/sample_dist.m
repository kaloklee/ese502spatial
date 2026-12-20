%Calculation of Sampling Distributions

k = 90 ;

n = length(SS) ;

OUT = zeros(k,17) ;

X(:,1) = ones(n,1) ;

X(:,2:3) = SS ;

for i = 1:k
   
   u = SIM(:,i) ;   
   
   x1 = SS(:,1) ;
   
   x2 = SS(:,2) ;
   
   y = ones(n,1) + .04*x1 +.08*x2 + u ;
   
   DAT = geo_regr(y,SS,SS) ;
   
   b = DAT{1} ;
   
   p = DAT{2} ;
   
   se = DAT{3} ;
    
   e = y - X*b ;
   
   var = (1/(n-(k+1))*e'*e ; 
   
   %OLS calculations
   
   b0 = X\y ;   
      
   e0 = y - X*b0 ;
   
   var0 = (1/n)*e0'*e0 ;
   
   se0 = sqrt( var0 * diag(inv(X'*X))) ;
   
   %construct output
   
   OUT(i,1:3)   = b'   ;
   OUT(i,4:6)   = se'  ;
   OUT(i,7:9)   = b0'  ;
   OUT(i,10:12) = se0' ;
   OUT(i,13)    = var0 ;
   OUT(i,14)    = var  ;
   OUT(i,15:17) = p'   ;
   
   i %counter for screen
   
end

   