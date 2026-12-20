function plot_function_3D_constrained()

% plottools

X = [0:.1:2]; 
Y = [0:.1:2.5];
n1 = length(X);
n2 = length(Y);
Z = zeros(n1,n2);

for i = 1:n1;
    
    x = X(i);
    
    for j = 1:n2;  
        
        y = Y(j);
             
        Z(i,j) = 20 + x + 2*y +25*(x^2) + 15*(y^2) + 2*x*y;
    
    end;
end;

%***************
% 3D PLOT
%***************

% surfc_ts(Y,X,Z);
% 
% colormap white

% axis([-1 1 -1 1  0 9])

b = [1 2]';
A = [25 1;1 15];
% a = 2.5;
% D = [1.25 1];

a = 13;
D = [5 4];
invA = inv(A);
thet = inv(D*invA*D')*(2*a + D*invA*b);

x = (1/2)*invA*(D'*thet - b)



