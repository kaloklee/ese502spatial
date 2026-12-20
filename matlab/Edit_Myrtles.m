%EDIT_MYRTLES


%Diseased Myrtles

x = L1(:,1);
y = L1(:,2);

xx = (x>=68)&(x<=166);
yy = (y>=68)&(y<=160);

z = xx.*yy;

I = find(z > 0);

LL1 = L1(I,:);


%Healthy Myrtles

x = L2(:,1);
y = L2(:,2);

xx = (x>=68)&(x<=166);
yy = (y>=68)&(y<=160);

z = xx.*yy;

I = find(z > 0);

LL2 = L2(I,:);

