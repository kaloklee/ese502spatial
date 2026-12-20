%PHIL_GRID is a script to generate a reference grid for philadelphia.

clear('s1','u1','U1', 's2','u2','U2','S'); 

s1 = [-75.30:.01:-74.95]';
u1 = length(s1);
U1 = ones(u1,1);

s2 = [39.85:.01:40.15]';
u2 = length(s2);
U2 = ones(u2,1);

S(:,1) = kron(s1,U2);
S(:,2) = kron(U1,s2);




