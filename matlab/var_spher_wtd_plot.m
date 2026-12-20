function OUT = var_spher_wtd_plot(M,opts)

% VAR_SPHER_WTD_PLOT estimates a spherical variogram parameters, p = (r,s,a), 
% for a given data set using weighted nonlinear least squares. This is an 
% approximation of GLS estimation in which the covariance matrix between estimators
% is assumed to be diagonal and the variance of each estimator, Gi, at distance, 
% Di, with bin size, Ni, and theoretical value, Vi(p) = spher(Di;p), is estimated 
% by [see Cressie, N.(1985) "Fitting variogram models by weighted least squares", 
% Mathematical Geology, 17:563-586].
% 
% var(Gi;p) = (Vi(p)^2)/Ni
% 
% Hence the weighted least squares estimator is given by the p that minimizes:
% 
% err = sum[ ((Gi - Vi(p))^2)/var(Gi;p) ]
%

%Written by: TONY E. SMITH, 2/20/98 [modified: 8/13/08]

%Functions called: variogram.m, var_fit_wtd.m, spher.m, var_plot.m
%
%INPUTS:  M = (nx3)-matrix of locations and data values,
%              M(i) = (Xi,Yi,Zi), i = 1:n
%      opts = (optional) structure of additional settings
%             opts.maxdist = (approximate) maximum distance
%                             to be considered. (Default = Dmax/2)
%             opts.binmax = maximum number of bins to be used.
%                            (Default = 100)
%
%SCREEN OUTPUT: Range, Sill, Nugget, plus Number of Iterations in fitting.

%PLOT OUTPUT: Plot of Variogram plus Spherical Fit

%OUTPUTS: OUT = cell(6,1) with
%         (i)   OUT{1}= [r,s,a] (= estimated [range,sill,nugget])
%         (ii)  OUT{2}= lag distance values, (Di, i=1:b) 
%         (iii) OUT{3}= empirical variogram values Gi at Di
%         (iv)  OUT{4}= spherical values Vi at Di
%         (v)   OUT{5}= number of iterations in FMINS
%         (vi)  OUT{6}= Max Distance used in variogram estimates


if nargin > 1
   
       
	[DAT,Lmax,bin_size,bin_last] = variogram(M,opts) ;

else
   
   [DAT,Lmax,bin_size,bin_last] = variogram(M) ;

end

D = DAT(:,1) ;

G = DAT(:,2) ;

Nb = size(DAT,1);

N = bin_size*ones(Nb,1);

N(end) = bin_last; %Modify last bin_size

y = zeros(1,3) ;

y(1) = max(D) ;      %initial estimate of range = max(D)

y(2) = std(M(:,3))^2 ;   %initial estimate of sill = sample variance

y(3) = max([0,min(G)]) ; %initial estimate of nugget

res = var_fit_wtd(y,D,G,N) ;

p = res.param;

iter = res.iter ;


OUT = cell(6,1) ;

OUT{1} = p ;

OUT{2} = D ;

OUT{3} = G ;

OUT{4} = spher(p,D) ;

OUT{5} = iter ;

OUT{6} = Lmax;

var_plot(OUT);

%At this point we check to see if variogram is flat

if p(2) - p(3) < 10^(-5)
    
    p(1) = 0;
    
    disp(' ');
	disp('*************************************************');
	disp(' ');
	disp('VARIOGRAM is essentially FLAT. RANGE set to ZERO');
	disp(' ');
	disp('**************************************************');
    
    OUT{1} = p ;
    
end


%Make Screen Output


%SCREEN OUTPUT

info.fmt = '%12.3f'; %print format

   
   info.rnames = strvcat(' ','RANGE','SILL','NUGGET','ITERATIONS');
  
   mat(:,1) = [p';iter];
   
disp(' ');
disp('SPHERICAL VARIOGRAM:');
mprint_new(mat,info) %Display Regression Results

disp(['MAXDIST = ',num2str(OUT{6})]);

