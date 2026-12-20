function L = cross_val_test(p);

% This calculate spherical covariogram values for a set of locations and
% computes kriging variance to find best bandwith.

r = abs(p(1)) ; 
s = abs(p(2)) ;
a = max([0 p(3)]) ; 

n = 30;

L = round(100*rand(n,2)) - 50*ones(n,2);

L0 = [0 0; L];

D0 = distance_mat(L0);

m = size(D0,1);

DAT = [[1:m]',D0(:,1)];

% order D0 by distance from (0,0)

DAT = sortrows(DAT,2);

I = DAT(:,1);

D0 = D0(I,:);

D0 = D0(:,I);

d0 = D0(2:m,1);  % Distance of all points to (0 0).

D0 = min(D0,r*ones(m,m)) ; % Flatten beyond range, r

% compute variogram

V = (a*ones(m,m)) +  (abs(s - a)).*...
          (((3*D0)./(2*r)) - ((D0.^3)./(2*r^3)));

% compute covariogram

C0 = s*ones(m,m) - V;

% compute k_var

S = [];

k_var = zeros(m-1,1);

for i = 1:m-1
    
   S = union(S,i+1); % current prediction set for (0,0)
   
   C = C0(S,S);
   
   c = C0(S,1);
   
   k_var(i) = s - c'*inv(C)*c;
   
%    if i == r + 3
%        
%        r = r;
%        
%    end
   
end

plot(d0,k_var,'.','MarkerSize',20);
 
 