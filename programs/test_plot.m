function test_plot(f1,f2)

b = 1;

s1 = .95;

s2 = .05;

%[k1,k2] = dist_double_power_wts_transform_plot(b,f1,f2);

x = [5:.01:10];

y1 = log(s1)*log(1 - f2.^x);

%plot(x,y1); hold on;

y2 = log(s2)*log(1 - f1.^x);

z = (y1 - y2).^2;

plot(x,z); 





