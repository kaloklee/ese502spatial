function C = moran_comparison()

W = [0 .5 0;0 0 .8;.6 0 0];

W = W/max(eig(W));

WW = W'*W;

N = 1000;

Comp = zeros(N,1);

E = randn(3,N);

a = sum(sum(W))/3;

for i = 1:N
    
    e = E(:,i);
    
    Comp(i) = sqrt((e'*WW*e)/(e'*e));
    
end 

C = mean(Comp)/a;

