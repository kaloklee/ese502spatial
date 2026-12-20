function results = ols_ts(y,X,vnames,no_int);

%OLS_TS is my version of OLS, including a scaling of data to avoid
%instabilities. It also uses my version of LeSage's ols (with tinv)
%and my version of prt_reg (prt_reg_ts).

%INPUTS: y = n-vector dependent variable data
%        X = nxk vector of explanatory variables 
%            (constant is included automatically)
%   vnames = names of variables, for example
%             strvcat('y','var1',var2').
%   no_int = (optional) set equal to 1 if no intercept is to be used%          
%
%
%OUTPUTS: a structure
%        results.meth  = 'ols'
%        results.beta  = bhat     (nvar x 1)
%        results.tstat = t-stats  (nvar x 1)
%        results.yhat  = yhat     (nobs x 1)
%        results.resid = residuals (nobs x 1)
%        results.sige  = e'*e/(n-k)   scalar
%        results.rsqr  = R-squared     scalar
%        results.rbar  = adjusted R-squared scalar
%        results.dw    = Durbin-Watson Statistic
%        results.nobs  = nobs
%        results.nvar  = nvars
%        results.y     = y data vector (nobs x 1)
%        results.bint  = (nvar x2 ) vector with 95% confidence intervals on beta


[n k] = size(X);

% if nargin == 3
%     
% 	X = [ones(n,1),X];
%     
% end

%Now rescale data to avoid possible instabilities

S = inv(diag(max(abs(X)))) ;

x = X*S ;

%Now run LeSage's ols using (y,x):

[nobs nvar] = size(x); 

nobs2 = size(y,1);

 if (nobs ~= nobs2); 
     
     error('x and y must have same # obs in ols'); 
     
 end

results.meth = 'ols';
results.y = y;
results.nobs = nobs;
results.nvar = nvar;

[q r] = qr(x,0);
xpxi = (r'*r)\eye(nvar);

results.beta = xpxi*(x'*y);
results.yhat = x*results.beta;
results.resid = y - results.yhat;
sigu = results.resid'*results.resid;
results.sige = sigu/(nobs-nvar);
tmp = (results.sige)*(diag(xpxi));
sigb=sqrt(tmp);
tcrit=-tinv(.025,nobs-nvar);
results.bint=[results.beta-tcrit.*sigb, results.beta+tcrit.*sigb];
results.tstat = results.beta./(sqrt(tmp));
ym = y - mean(y);
rsqr1 = sigu;
rsqr2 = ym'*ym;
results.rsqr = 1.0 - (rsqr1/rsqr2); % r-squared
rsqr1 = rsqr1/(nobs-nvar);
rsqr2 = rsqr2/(nobs-1.0);
if rsqr2 ~= 0
results.rbar = 1 - (rsqr1/rsqr2); % rbar-squared
else
    results.rbar = results.rsqr;
end;
ediff = results.resid(2:nobs) - results.resid(1:nobs-1);
results.dw = (ediff'*ediff)/sigu; % durbin-watson

%LeSage ols done.

%Now redefine appropriate scaled values

bb = results.beta;

b = S*bb ; %This factors out the rescaling effect as seen below:

%EXPLANATION: Z = X*S => bb = inv(Z'*Z)*Z'*y
%                              = inv[S'*(X)'*(X)*S]*S'*(X)'*y
%                              = inv(S)*inv[(X)'*(X)]*inv(S')*S'*(X)*y
%                              = inv(S)*{inv[(X)'(X)]*(X)'*y}
%                              = inv(S)*b
%             => b = S*bb.

results.beta = b;

results.bint = S*results.bint;

resuts.yhat = X*b;

e = y - X*b ;

results.resids = e;

results.sige = e'*e/(n-k-1);

if nargin == 3

	names = vnames(2:k+1,:);
    
	vnames = strvcat(vnames(1,:),'constant',names);
    
end

%prt(results,vnames);

%Finally, run appropriate version of LeSages's prt:

prt_reg_ts(results,vnames);
