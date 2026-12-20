function L = neg_lik(rho,W,e)

%NEG_LIK is the negative (concentrated) likelihood function
%
%INPUTS: (i) rho = value of rho
%        (ii)   W = weight matrix
%        (iii)  e = error vector
%        
%OUTPUT: L = value of concentrated likelihood 

n = length(W) ;

B = sparse( eye(n) - rho * W) ;

d = det(B) ;

if d <= 0
   
   error('matrix (I-rho*W) is not pd')
   
end

L =  (n/2) * log((1/n)*e'*B'*B*e) - log(det(B));