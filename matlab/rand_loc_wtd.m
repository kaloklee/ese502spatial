function loc = rand_loc_wtd(X,M,N,s)

% RAND_LOC_WTD distributes random points in a series of polygons WEIGHTED
%              by a 'reference measure' like population.

% FUNCTIONS CALLED: polyform.m, rand_loc.m

% INPUTS: X = boundary file in format of 'polyform.m'
%         M = reference measure values for each polygon of X
%             (assumed to be in same order as polygons of X)
%         N = total number of points to be generated.
%         s = optional specification of random seed. Default seed = 23311.
%                  s = 1 if random seed is to be used.
%                  s = 5_digit positive integer to be used as seed 

% OUTPUT: loc = Nx2-vector of all point coordinates generated.


% Generate sampling probabilites over polygons

% assertions for compiling

%mbintscalar(N);
%mbintscalar(s);

% Set random seed

if nargin == 3
   
   s = 23311; %forest seed (default)   
    
   %s =      ; %myrtles seed
   
elseif s == 1
   
   s = round(100000*rand(1))
   
else
   
   s = s;
   
end

rand('seed',s);

%r_out = zeros(1,2); % Place holders for rand_num output

k = length(M) ; % number of polygons

u = ones(1,k);

m = u*M ;

P = M/m ;

% Form cdf

F = zeros(k,1);

F(1) = P(1) ;

i = 2 ;

while i <= k
   
   F(i) = P(i) + F(i-1) ;
   
   i = i + 1;
   
end

% Construct Polygon Sample Numbers

Num = zeros(k,1) ;

i = 1 ;

while i <= N
   
   x = rand(1,1) ;
         
   j = 1 ;
   
   % Locate Polygon Interval containing x
   
   while j <= k
      
      if x <= F(j)
         
         Num(j) = Num(j) + 1 ;
         
         break
         
      end
      
      j = j + 1 ;
      
   end
   
   i = i + 1 ;
   
end

% Now sample random points

Z = polyform(X);

loc = rand_loc(X,Z,Num) ;

