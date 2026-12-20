function plot_saddle_pt()

plottools

X = [0:.3:10]; 
Y = [0:.3:10];
n = length(X); 
Z = zeros(n,n);

s1 = 1.8;
s2 = 2.1

for i = 1:n; 
    for j = 1:n;  
        
        x = X(i);
        
        y = Y(j);  
               
               
        N1 = exp(-( (x-3)^2 + (y-6)^2 )/s1 );
        
        N2 = exp(-( (x-6)^2 + (y-3)^2 )/s2 );
        
        Z(i,j) = 5 + 4*N1 + 2*N2;       
          
    end;
end;

%***************
% 3D PLOT
%***************

surfc_ts(Z);

colormap white

% axis([-1 1 -1 1  0 9])



