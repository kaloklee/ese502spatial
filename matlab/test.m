function G0 = test(G)

G0 = zeros(20,4);

for i = 1:20
    
    g = -sort(-G(i,:));
    
    G0(i,:) = g(1:4);
    
end