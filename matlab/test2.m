function test2(A,lam,thet)

a = A(1,1); 
b =A(1,2);
c = A(2,1);
d = A(2,2);
I = eye(2);

C = [lam thet;-thet lam];

M = [(a*I)-C,b*I;c*I,(d*I)-C];
    
% det(M)

% det([((a*I)-C)*((d*I)-C)-b*c*I])

[((a-lam)*(d-lam))-(thet^2)-b*c, thet*((a-lam)+(d-lam))]

[det(A-lam*I)-(thet^2),thet*trace(A-lam*I)]