function likelihood_plot(n,sig)

% This plots simulated normal likelihood functions for n samples from
% N(1,sig^2).

% mu = [0:.01:2];

y = randn(n,1) + ones(n,1);

y_bar = mean(y);

density = pdf('Normal',ones(n,1),sig*ones(n,1),y)


% NOW use this to construction lik.




