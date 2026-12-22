function T = trace_prod(A,B);

%Quick way to calculate trace(A*B)

T = sum(sum((A' .*B)));