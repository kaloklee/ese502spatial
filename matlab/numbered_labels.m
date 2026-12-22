function L = numbered_labels(n);

% creates labels [p1; p2; ... ; pn]

L = [];

for i = 1:n
    
    L = char(L,strcat('p',num2str(i)));
    
end

NOTE: To export L to a text file:

L = numbered_labels(1000)

now they are displayed on screen

copy and

