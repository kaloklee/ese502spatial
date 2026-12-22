function [OUT,cov,DAT] = sem(y,X,W,vnames,val)

%SEM computes the Spatial Error Model, regressing y on X given weights W 
%    using the multivariate FMINS procedure in MATLAB.

%Written by: TONY E. SMITH, 4/10/98 (Modified: 1/13/2014)

%NOTE: P-values are only reported if StatToolbox is running.


%INPUTS: (i)   y = n-vector of yi values
%        (ii)  X = (nxk)-matrix of explanatory variables
%                  (Xi1,..,Xik) [NOT including unit vector]
%        (iii) W = (nxn)-matrix of spatial weights
%        (iv)  vnames = (optional) names of variables in X. If the variables 
%              are say "altitude" and "temperature", then set:
%              vnames = strvcat('altitude','temperature');For the 
%              case of a single variable, say "altitude", just 
%              write 'altitude'.
%        (v)   val (optional) = vector if eigenvalues of W.
%              [NOTE: for large W-matrices it pays to compute
%               eigenvalues ONCE and then use these as inputs]

%OUTPUT: OUT = nX6 matrix with columns:
%        OUT(:,1) = SEM predicted yHats .
%        OUT(:,2) = Observed y values .
%        OUT(:,3) = SEM residual vector, r .
%        OUT(:,4) = Weighted residuals, W*r .
%        OUT(:,5) = OLS residuals, r0 .
%        OUT(:,6) = Weighted OLS residuals, W*r0 .
%
%        cov = Asymptotic covariance matrix
%
%        DAT = [B*y,B*X] = transformed data
%               
%        NOTE: The residual vector, r, is for the reduced
%              OLS model, B*y = B*X*b + e. Hence, a comparison
%              of the regressions, (r0 on W*r0) and (r on W*r),
%              indicates the degree to which the SEM model has
%              reduced (W-type) spatial autocorrelation.
%
%
%SCREEN OUTPUT:
%
%         TABLE1: (REGRESSION RESULTS)
%                 beta coeffs plus z-values for significance tests
%                 (If MATLAB Statistics Toolbox is present, the P-values
%                  are also displayed as 'PROB').
%
%         TABLE2: (GOODNESS OF FIT)
%                 Ps_R2 = Pseudo R-Square (in reduced model)
%                 Sq-Corr = squared correlation coefficient
%                 Lik = value of log likelihood
%                 AIC = Akaike Information Criterion
%                 AIC_corrected = Modified version for Regression
%                 BIC = Bayes (or Schwarz) Information Criterion
%
%         TABLE3: (AUTOCORRELATION PARAMETER)
%                 Rho estimate plus z-value for significance tests
%                 (If MATLAB Statistics Toolbox is present, the P-values
%                  are also displayed as 'PROB').
%
%         TABLE4: (TESTS OF SPATIAL AUTOCORRELATION MODEL)
%                 LR  = likelihood ratio for spatial autocorrelation
%                 Com-LR = likelihood ratio for common-factor hyp.

%PLOT OUTPUT: See the program SEM_PLOT to plot output.

%dbstop if error;

t0 = clock;  %start timer

[n,k] = size(X) ;

%Augment X with unit vector

X0 = X ;

clear('X') ;

X(:,1) = ones(n,1) ;

X(:,2:k+1) = X0 ;

%Initial OLS estimation of beta

b = X\y ;

r0 = y - X * b ; %OLS residuals

var0 = (1/n)*r0'*r0 ; %OLS error variance

%Eigen values

if nargin == 5
   
   high = 1/max(val); 
    
   low = - high;
   
elseif nargin < 5
   
   val = real(eig(full(W)));

   high = 1/max(val); 
    
   low = - high;

end


%Estimate rho, beta, and e

   
   [rho,fval,exitflag] = fminbnd('sem_lik_rho',low,high,[],low,high,val,W,y,X) ;
   
	B = speye(n) - rho * sparse(W) ;

	b = inv(X'*B'*B*X)*X'*B'*B*y;

	e = y - X * b ;  
   

%Compute Log Likelihood 

var = (1/n) * e'*B'*B*e ; %Final residual variance

LogDet = sum(log(1 - rho*val)) ;

L = -(n/2)*(1 + log(2*pi) + log(var)) + LogDet ;

LR = n * (log(var0) - log(var)) + 2 * LogDet ;


%COMMON FACTOR HYPOTHESIS

XX(:,1:k+1) = X ;

XX(:,(k+2):(2*k)+1) = W*X0 ; %Note that X0 is used to avoid (1,W*1) singularity

if rank(XX'*XX) < (2*k)+1
    
    S = inv(diag(max(abs(XX))));
    
    XX = XX*S;
    
end
         
   M = eye(n) - XX*inv(XX'*XX)*XX' ;
   
   e0 = M*y ;
   
   e1 = M*(W*y) ;
   
   z = fminbnd('slm_lik',low,high,[],val,e0,e1,n) ; 
   
   
   %Compute Log Likelihood
   
   lam = min([z ,high - .001]) ;
   
   lam = max([lam,low + .001]) ;
   
   B0 = eye(n) - lam * W;
   
   b0 = inv(XX'*XX)*XX'*B0*y ;
   
   e0 = y - lam*W*y - XX*b0 ;
   
   var0 = (1/n) * e0'*e0 ;
   
   u = ones(length(val),1);
   
   LogDet = u'*log(1 - lam*val) ;
   
   L0 = -(n/2)*(1 + log(2*pi) + log(var0)) + LogDet ;
   
   %Need to compute L1 (for SEM) as a special case of L0
   
   b1(1,1) = (1 - rho)*b(1);
   b1(2:k+1,1) = b(2:k+1);
   b1(k+2:2*k+1,1) = - rho*b(2:k+1);
   
   e1 = y - rho*W*y - XX*b1 ; %(I-rho*W)*(y - X*b) = B*(y - X*b)
   
   var1 = (1/n) * e1'*e1 ;
        
   LogDet = u'*log(1 - rho*val) ;
   
   L1 = -(n/2)*(1 + log(2*pi) + log(var1)) + LogDet ;
     
   LR0 = 2*(L0 - L1) ;
   


%Calculate Asymptotic Covariance Matrix for the parameter
%vector, (b,var,rho)

G = W*inv(sparse(B)) ;

I(1:k+1,1:k+1) = var*X'*B'*B*X ;

I(1:k+1,k+2) = zeros(k+1,1) ;

I(1:k+1,k+3) = zeros(k+1,1) ;

I(k+2,1:k+1) = I(1:k+1,k+2)' ;

I(k+2,k+2) = n/2 ;

I(k+2,k+3) = var*trace(G) ;

I(k+3,1:k+1) = I(1:k+1,k+3)' ;

I(k+3,k+2) = I(k+2,k+3) ;

I(k+3,k+3) = (var^2)*trace(G*(G' + G)) ;

cov = (var^2)*inv(I) ;

se = sqrt(diag(cov)) ;


%SCREEN OUTPUT

info.fmt = '%12.6f'; %print format

%Make Coefficient Display

z = b./se(1:k+1);

%Construct Variable Names

if ~exist('vnames')

    nvar = k;
    
    vnames = [];
    
    for i=1:nvar
        
        tmp = ['Variable ',num2str(i)];
    
        vnames = strvcat(vnames,tmp);
        
    end;
    
 end;


if exist('normcdf') == 2  %check to see if statistics toolbox exists
   
   prob = 2*( 1 - normcdf(abs(z)) );   
    
   
   info.cnames = strvcat('COEFF','Z-VAL','PROB');
   info.rnames = strvcat('VAR','const',vnames);
  
   mat(:,1) = b;
   mat(:,2) = z;
   mat(:,3) = prob;
	
     
else %otherwise, just report the z-values
   
   
   info.cnames = strvcat('COEFF','Z-VAL');
   info.rnames = strvcat('VAR','const',vnames);
  
   mat(:,1) = b;
   mat(:,2) = z;
   
     
end

disp(' ');
disp('FINAL REGRESSION RESULTS:');
disp(' ');

mprint(mat,info) %Display Regression Results


%Make Autocorrelation Display

clear( 'mat','info');

info.fmt = '%12.6f';

rho_z = rho/se(k+3);

mat(1,1) = rho;
mat(1,2) = rho_z;
   
info.rnames = strvcat(' ','rho');  

if exist('normcdf') == 2 %Check for Stat Toolbox  
   
   info.cnames = strvcat('VAL','Z-VAL','PROB');

	mat(1,3) = 2*(1 - normcdf(abs(rho_z))); 

else
   
   info.cnames = strvcat('VAL','Z-VAL');
   
end

disp(['Variance = ',num2str(var)]);

disp(' ');
disp('AUTOCORRELATION RESULTS:');
disp(' ');

mprint(mat,info);

   
%Goodness-of-Fit Display

yy = X*b ;

y1 = y - mean(y) ;

y2 = yy - mean(yy) ;

corr = (y1'*y2)/(norm(y1)*norm(y2)) ;

U = ones(n,1) ;

D = eye(n) - (1/n)*U*U' ; %Deviation Matrix


b = inv(X'*B'*B*X)*X'*B'*B*y;

%Compute EXTENDED R-SQUARE 

%    NOTE: These formulas are the same as the regular version, 
%    but the "variance explained" interpretation no longer holds. 

e = y - X*b;

Ext_R2 = 1 - (e'*e)/(y'*D*y);
                                     
Ext_R2_Adj = 1 - ((n-1)/(n-(k+1)))*(e'*e)/(y'*D*y);

%Compute Squared Correlation

yhat = X*b;

corr = (yhat'*D*y)/((n-1)*std(yhat)*std(y));

%Compute Kullback_Leibler (KL) R-SQUARE

% uu = ones(n,1);
% 
% mu = (uu'*B'*B*y)/(uu'*B'*B*uu);
% 
% e = y - X*b;
% 
% RKL =  1 - (e'*B'*B*e)/((y - mu*uu)'*B'*B*(y - mu*uu));
% 
% RKL_Adj =  1 - ((n-1)/(n-(k+1)))*(e'*B'*B*e)/((y - mu*uu)'*B'*B*(y - mu*uu));

%Compute corrected AIC (AIC_c) [Burnham and Anderson, MODEL SELECTION...,p.66]

K = k + 3; %Number of parameters estimated (b + var + rho)

AIC = 2*(-L + K);

AIC_c = AIC + 2*K*(K+1)/(n-K-1);

BIC = 2*(-L) + K*log(n);
   
disp(' ');
disp('GOODNESS-OF-FIT RESULTS:');
disp(' ');

disp(strvcat(['Extended R-Square      = ',num2str(Ext_R2)])); 
disp(strvcat(['Extended R-Square Adj  = ',num2str(Ext_R2_Adj)]));
disp(strvcat(['Squared_Correlation  = ',num2str(corr^2)]));
%disp(strvcat(['KL R-Square          = ',num2str(RKL)])); 
%disp(strvcat(['KL R-Square Adj      = ',num2str(RKL_Adj)])); 
disp(strvcat(['Log Likelihood Value = ',num2str(L)])); 
disp(strvcat(['AIC = ',num2str(AIC)])); 
disp(strvcat(['AIC_corrected = ',num2str(AIC_c)])); 
disp(strvcat(['BIC = ',num2str(BIC)])); 

%Test Display

clear('mat','info');

info.fmt = '%12.6f';

mat(1,1) = LR;
mat(2,1) = LR0;

info.rnames = strvcat('TEST','LR','Com-LR');

if exist('chi2cdf') == 2 %Check for Stat Toolbox     
        
   mat(1,2) = 1 - chi2cdf(LR,1);
   mat(2,2) = 1 - chi2cdf(LR0,k);
   
   info.cnames = strvcat('VAL','PROB');
   
else
   
   info.cnames = strvcat('VAL');
      
end

disp(' ');
disp('TESTS OF SEM MODEL:');
disp(' ');

mprint(mat,info);


%Prepare OUTPUT

OUT(:,1) = yy ; %SEM predicted y's

OUT(:,2) = y ; %Observed y's

r = B*y - B*X*b ; %SEM Residuals (Transformed model)

% Compute Moran

u = ones(n,1);

s = u'*W*u ; %Should be equal to n for row normalized W

I = (n/s)*(r'*W*r)/(r'*r); %Moran's I

%Calculate Moments

M = eye(n) - X*inv(X'*X)*X' ;

%Calculate fast trace [ tr(A*B) = sum(sum(A.*B')) ]

trMW = sum(sum(M.*W'));

mu = (n/s)*trMW/(n-(k+1));

% mu = (n/s)*trace(M*W)/(n-(k+1));

MW = M*W;

trMWMW = sum(sum(MW.*(MW)'));

if sum(sum(abs(W - W'))) == 0 % W is symmetric  

    var = ((n/s)^2)*(( 2*trMWMW + (trMW)^2 )/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
    
else   
    
    MWt = M*W';
    
    trMWMWt = sum(sum(MW.*(MWt)'));
    
    var = ((n/s)^2)*(( trMWMW + trMWMWt + (trMW)^2 )/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
    
end

% var = ((n/s)^2)*((trace(M*W*M*W') + trace(M*W*M*W) + ...
%       ((trace(M*W))^2))/((n-(k+1))*(n-(k+1)+2))) - (mu^2) ;
   
sig = sqrt(var);

z = (I - mu)/sig ;

p = 1 - normcdf(z);

OUT(:,3) = r ;

OUT(:,4) = W*r ; %Weighted residuals

OUT(:,5) = r0;

OUT(:,6) = W*r0;

OUT(:,7) = B*r;

disp(['MORAN z-score and p-value = (', num2str(z),',',num2str(p),')']);

DAT = [B*y,B*X];


ELAPSED_TIME = etime(clock,t0)

