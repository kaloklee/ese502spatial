function freq = Random_Regression_sim(N)

% This function simulates N versions of Random_Regression

% This script generates 1000 random normal samples of y and 100 independent
% variables (x1, x2,..,x100). A regression is run, and the number of
% "significant" variables at the .05 level is computed

n = 1000;
freq = zeros(N,1);

for i = 1:N
    y = randn(n,1);
    X = randn(n,100);
    res = ols_ts_silent(y,X);
    t = res.tstat;
    freq(i) = sum(abs(t) > 1.96);
end

hist_ts(freq);