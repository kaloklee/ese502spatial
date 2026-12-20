function results = sp_lag_cross_validation(y,X,W)

%Does "Leave-one-Out" cross validation of sp_lag.

%INPUTS: same a sp_lag_silent model.

%OUTPUTS:      results.pred = predicted values for each y(i)
%            results.resids = residuals for each of the n predictions
%         results.fractions = 1 - |res_i|/|y(i)|


n = length(y);

pred = zeros(n,1);

resids = zeros(n,1);

XX = [ones(n,1),X];

for i = 1:n
    
    %Compress (y,X,W) to remove i_th data point
    
    y0 = y;
    
    y0(i) = [];
    
    X0 = X;
    
    X0(i,:) = [];
    
    W0 = W;
    
    W0(i,:) = [];
    
    W0(:,i) = [];
    
    b = sp_lag_silent(y0,X0,W0);
    
    pred(i) = XX(i,:)*b;
    
    resids(i) = y(i) - pred(i);
    
end
    
results.pred = pred;

results.resids = resids;

results.fractions = 1 - abs(resids)./abs(y);