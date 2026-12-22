function hist_integer(y,opts)

% INPUTS:    y = n-vector of integer data
%       opts.x = optional vector of integer locations (bins)
%                Note 1: if max(x) < max(y) then last bin is y >= max(x)
%                Note 2: default x = 0:max(y)

if exist('opts')
    
    x = opts.x;
    
else

    x = 0:max(y);
    
end

n = length(x);

Hs = zeros(1,n);

for i = 1:n-1
    
    Hs(i) = size(find(y == x(i)),1);
    
end

if x(n) < max(y);
    
    Hs(n) = size(find(y >= x(n)),1);
    
else
    
    Hs(n) = size(find(y == x(n)),1);
    
end

bar(x,Hs,'y');
    
    
    
    