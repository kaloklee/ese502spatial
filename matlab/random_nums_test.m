% Random Numbers

%s = 23322;

s = 17^5;

n = 5000;

z = zeros(n,1);

i = 1;

while i <= n
   
   out = rand_tst(s);
   
   z(i) = out(1);
   
   s = out(2);
   
   i = i + 1 ;
   
end
