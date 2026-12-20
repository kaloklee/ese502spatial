function example()

t = [1000 2000]; 

x = [100 300]

T = sum(t);

a = 300; 

X = sum(x); Dx = ((x./t) - (X/T)*ones(1,2)).^2;

Gx = (t/T)*Dx'

xx = x - a*(t/T)

XX = sum(xx); Dxx = ((xx./t) - (XX/T)*ones(1,2)).^2;

Gxx = (t/T)*Dxx'
       


