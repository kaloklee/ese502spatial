function eigen_plot()

A = [5 0 0;0 4 3;0 -3 4] 

I = eye(3); 

r = [-.5:.001:.5];

n = length(r)

D = zeros(n,1);

for i = 1:n
    
    rho = r(i);
    
    D(i) = det(I-rho*A);
    
end

plot(r,D);