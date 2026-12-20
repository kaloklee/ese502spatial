function y = f1(x)

a = 2; 
b = 3; 
var = 2; 
mu = 4;

y = (1/(sqrt(2*pi*var)))*exp(a*x + b).*exp(-(1/(2*var))*(x - mu).^2);

