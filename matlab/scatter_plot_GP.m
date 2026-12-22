function scatter_plot_GP()

dbstop if error

m = 15;

[X,Y] = meshgrid(-m:m);

n = size(X,1);

V = zeros(n,n);

% construct covariance

t1 = 3;

t2 = 8;

v = 2;

% make vector form of X,Y

x = vec(X);

y = vec(Y);

% Now we have n^2 pairs (xi,yi), i=1,..,n^2

N = n^2;

for i = 1:N
    
    for j = 1:N
               
        C(i,j) = v*exp((-0.5)*(((x(i)-x(j))/t1)^2 + ((y(i)-y(j))/t2)^2));
        
    end
    
end

% Cholesky ( C = T*T')

C = C + .0001*eye(N);  % For numerical stability

T = chol(C)';

% So z ~ N(0,I) ->  V = T*z ~ N(0,T*T') = N(0,C)

z = randn(N,1);

v = T*z;

V = reshape(v,n,n);  %Transform back to matrix

% Now specify interpolation grid

[Xq,Yq] = meshgrid(-m:0.5:m);

% Interpolate at the query points, and specify cubic interpolation.

Vq = interp2(X,Y,V,Xq,Yq,'spline');

% Plot the result.

figure
surf(Xq,Yq,Vq);
title('Spline Interpolation Over Finer Grid');
view(-41.5,64);
