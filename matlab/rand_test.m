% rand_test

s = 23311 ; 

N = 1000;

list = zeros(N,1);

for i = 1:N 
   
    [u,x] = rand_num(s);
            
    list(i) = u ;
            
    s = x ;

end