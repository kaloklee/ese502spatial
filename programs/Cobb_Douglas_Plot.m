% COBB_DOUGLAS_PLOT gives a plot of the Cobb_Douglas Function

%Construct Function

x1 = [0:.01:2];
x2 = [0:.01:2];
a = .5;

n1 = length(x1);
n2 = length(x2);

y = zeros(n1,n2);

for i=1:n1
    
    for j = 1:n2
        
        y(i,j) = (x1(i)^a)*(x2(j)*(1-a));
        
    end
    
end

%Plot Function

contour3(x1,x2,y) ; 



