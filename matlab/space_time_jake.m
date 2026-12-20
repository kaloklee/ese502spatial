function space_time_jake(LT)

% This function performs Jake's regression for space-time lymphoma

LT = sortrows(LT,3);

L = LT(:,1:2);

T = LT(:,3);

n = length(T);

Tdiff = zeros(187,1);

Dist =  zeros(187,1);

for i = 2:length(T)
    
    Tdiff(i) = T(i) - T(i-1);
    
    Dist(i) = norm(L(i,:)-L(i-1,:));
    
end

plot_regr(Tdiff,Dist);

ols_ts(Tdiff,Dist);
    