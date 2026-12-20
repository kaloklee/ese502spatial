function OUT = krige_cross_val(y,L,H)

% This procedure does Ordinary Kriging with cross-validation to determine
% optimal bandwidth.  
%
%Written by: TONY E. SMITH, 1/2/12
%
%INPUTS: (i)   y  = (n,1) vector of dependent variable values
%                   at n sample locations.
%        (ii)  L = (n,2) matrix of sample location coordinates.
%                  [we assume all points are distinct, d(i,j)>0 ]
%
%        (iv)  H  = Set of bandwidth values for Kriging prediction.
%                   NOTE: If there are less than 3 points within distance, h,
%                   of a given point, then the three closest points are used.
%

%Error Check

dbstop if error;

%Initial Settings

M(:,1:2) = L ;

N = size(L,1);

D = distance_mat(L) ;

M(:,3) = y ;

disp(' ');
disp('Beginning covariogram estimation');
disp(' ');

% %************
% 
% opts.maxdist = 30000;
% 
% res = var_spher(M,opts) ;
% 
% %*************

res = var_spher(M);  % uses default maxdist + bins

p = res.param ; %parameter vector for variogram


clear('M') ;

%Construction of Covariance Matrix
	
C = p(2)*ones(N,N) - spher_mat(p,D) + p(3)*eye(N) ;

%Check rank of C

if rank(C) < size(C,1) %not of full rank
    
    C = C + .0000001*eye(N); %add to diag (like ridge regression)
    
end
   
invC = inv(C);

U = ones(N,1);

mu = (U'*invC*y)/(U'*invC*U);
   
%Note: mu and p are now defined for use in Kriging

%Compute Kriged Values and Standard Errors

disp(' ');
disp('Begin Kriging');
disp(' ');

KRIGE = zeros(N,1) ;

RES = y - U*mu ;

m = length(H);

RMSE = zeros(m,1); 

for j = 1:m
    
    h = H(j);

    for i = 1:N   

       %Identify points within distance h of location i
      
       Di = D(i,:);
       
       K = find(Di <= h); % points within distance h of i (includes i)

       if length(K) < 4 % (includes i)

          %find three closest points

          list(:,1) = [1:N]' ;

          list(:,2) = Di ;

          ngh = sortrows(list,2) ; 

          K = ngh(1:4,1) ; % (includes i)

       end

       %Compute local covariances
       
       row_i = K == i;
       
       K(row_i) = []; % remove point i
       
       Ci = C(K,K);       
       
       invCi = inv(Ci) ; %inverse of local cov matrix

       c = C(K,i);
       
       u = ones(length(c),1) ;

       KRIGE(i) = mu + (c' + ((1 - c'*invCi*u)/(u'*invCi*u)))*invCi*RES(K) ;  
       
       DIFF(i) = y(i) - KRIGE(i);       

    end
    
    RMSE(j) = sqrt((1/N)*sum(DIFF.^2));
    
end

plot(H,RMSE,'.k','MarkerSize',20); hold on;

plot(H,RMSE,'k'); hold on;
    
    


%Prepare Output

% OUT{1} = mu ;
% OUT{2} = p ;
% OUT{3} = KRIGE ;
% OUT{4} = STD_ERR;
