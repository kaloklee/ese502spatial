function T = trace_prod(A,B);

%Quick way to caluculate trace(A*B)

T = sum(sum((A' .*B)));