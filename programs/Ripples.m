%Ripple Effects

u = ones(10,1);

W = diag(.5*u,-1) + diag(.5*u,1);

r = .3;

e = zeros(11,1);

e(6) = 1;

M0 = e;
M1 = r*W*e;
M2 = r*W*M1;
M3 = r*W*M2;
M4 = r*W*M3;
M5 = r*W*M4;
M6 = r*W*M5;

a = r*.5;

V = [M0(6),       1;
     M1(6),       0;
     M2(6), (a^2)*2;
     M3(6),       0;
     M4(6), (a^4)*6;
     M5(6),       0;
     M6(6), (a^6)*20]