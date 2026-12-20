function OUT = rand_gen(N,seed)


%RAND_GEN generates a list of N random numbers in [0,1]
%using the seed, s (optional). 

if nargin == 2
   
   s = seed;
   
else
   
   s = 23311 ; % default seed
   
end


OUT = zeros(N,1);

for i = 1:N 
   
    [u,x] = rand_num(s);
            
    OUT(i) = u ;
            
    s = x ;

end