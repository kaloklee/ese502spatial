function L = sp_lag_lik(r,low,high,E,W,Y,n,N)
%SP_LAG_LIK_REPS a version of SP_LAG_LIK for replicates

%
%INPUTS: (i)   r = value of rho
%        (ii)  [low,high] = permissible lamda range
%        (iii) val = eigenvalues of W
%        (iv)  B,Y,n,N
%        
%OUTPUT: L = value of likelihood 

S = 0;

B = eye(n) - r*W;

for i = 1:N
   
   S = S + Y(:,i)'*B'*B*Y(:,i) ;
   
end


LogDet = sum(log(1 - r*E));

L =  (n/2) * log((1/N)*S) - LogDet;