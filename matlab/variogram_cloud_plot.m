function variogram_cloud_plot(M,d);

%VARIOGRAM_CLOUD_PLOT plots variogram values for every point pair. 

%Written by: TONY E. SMITH, 8/04/08
%
%INPUTS:  M = (nx3)-matrix of locations and values,
%              M(i) = (Xi,Yi,Zi), i = 1:n
%          d = (optional) maximum distance to be considered
%              Default = Dmax/2

dbstop if error;

n = length(M(:,1)) ; %number of locations

%Compute matrix, D, of pairwise distances

X = M(:,1) ; %column vector

Y = M(:,2) ; %column vector

U = ones(n,1) ; %column vector

XX = X*U' - U*X' ;

YY = Y*U' - U*Y' ;

D = sqrt(XX.^2 + YY.^2) ;

clear('X','Y','XX','YY') 

D = tril(D) ;  %take lower triangular part

%Now reduce to nonzero distances and determine range

[S(:,1),S(:,2),S(:,3)] = find(D) ;

clear('D');

% Eliminate zero-distance pairs

Rows = find(S(:,3) > 0);

S = S(Rows,:);

% The matrix S has rows (i,j,d) containing the row,
% column, and values of all positive distances 

Dmin = min(S(:,3)) ;

Dmax = max(S(:,3)) ;  

dist_flag = 0;

bin_flag = 0;

Dmin = min(S(:,3)) ;

Dmax = max(S(:,3)) ;

%Set BandWidth if not already specified

if (nargin < 2)

    d = Dmax/2 ; %maximum relevant distance
 
end

if Dmin >= d   

    error('Dmin >= max distance') ; 
  
end
 
if (Dmax < d)  %check to see if d is too large
  
  d = Dmax ; 
  
end
   
S = sortrows(S,3); %sort by distance

Rows = find(S(:,3) <= d);

S = S(Rows,:); %keep only distances <= d

N = size(S,1);

D = S(:,3);

V = zeros(N,1);

Z = M(:,3);

S1 = S(:,1);

S2 = S(:,2);

V = (Z(S1) - Z(S2)).^2;

disp(['Maximum Distance = ',num2str(d)]);

plot(D,V,'.');

