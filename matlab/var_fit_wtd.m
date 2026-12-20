function results = var_fit_wtd(y,D,G,N)

%VAR_FIT_WTD = weighted least-squares fit of spherical variogram.

%Written by: TONY E. SMITH, 2/20/98
%Modified with Truncation at max(D)/2, 2/23/04
%
%Functions called: err_fit.m
%
%INPUTS:
%
%  (i)   y = [ r0 s0 n0] = initial values of [r s n]
%  (ii)  D = vector of distance values
%  (iii) G = vector of empirical variogram values
%  (iv)  N = vector of bin frequencies
%  
%OUTPUTS: results.param = [r,s,a] = estimated range, sill, and 
%                  nugget values of the spherical variogram.
%         results.iter  = number of iterations (max = 600)

% [p,opt] = fminsearch('err_fit',y,[],u,D,G);
% 
% p = abs(p) ;

timeo = clock;

[p,err,exitflag,output] = fminsearch('err_fit_wtd',y,[],D,G,N);

time_fminsearch = etime(clock,timeo); %check if too long

%*********************************
%p(3) = max([0 p(3)]); %Make nonegative
%************************************

%*********************************
%Check for nonnegative nugget

if p(3) < 0
          
    y0 = y(1:2);
    
    [p0,err,exitflag,output] = fminsearch('err_fit_wtd_zeroed',y0,[],D,G,N);    
    
    p = [p0,0];
    
	disp(' ');
	disp('*******************************************************');
	disp(' ');
	disp('New estimation done with NUGGET truncated to ZERO');
	disp(' ');
	disp('*******************************************************');
    
end   
    
%************************************

if exitflag == 0 
    
	fprintf(1,'VAR_FIT_WTD: convergence not obtained in %3d iterations \n',output.iterations);
	
	y0 = y(2:3);
	
	[p0,err,exitflag,output] = fminsearch('err_fit_wtd_truncated',y0,[],D,G,N); %re-solves with range = max(D)
	
	p = [max(D),p0];
	
	disp(' ');
	disp('*******************************************************');
	disp(' ');
	disp('New estimation done with RANGE truncated to BANDWIDTH');
	disp(' ');
	disp('(Depending on data, you may wish to increase BANDWIDTH)');
	disp(' ');
	disp('*******************************************************');

end

if p(1) > max(D)    
   
	y0 = y(2:3);
	
	[p0,err,exitflag,output] = fminsearch('err_fit_wtd_truncated',y0,[],D,G,N); %re-solves with range = max(D)
	
	p = [max(D),p0];
	
	disp(' ');
	disp('*******************************************************');
    disp(' ');
    disp('RANGE estimate exceeds BANDWIDTH');
	disp(' ');
	disp('New estimation done with RANGE truncated to BANDWIDTH');
	disp(' ');
	disp('(Depending on data, you may wish to increase BANDWIDTH)');
	disp(' ');
	
end

%********************************
%p(3) = max([0 p(3)]); %Make nonegative
%*********************************

if p(3) < 0  %Check for negative nugget
    
    %re-solves with [r,n] =[max(D),0]
    
    r0 = max(D);
    
    s0 = y(2);
    
    [p0,err,exitflag,output] = fminsearch('err_fit_degenerate',s0,[],r0,u,D,G); 

    p = [r0,p0,0];
    
    disp(' ');
	disp('************************************************************');
	disp(' ');
	disp('Very bad fit. RANGE set to MAX PAIRWISE DISTANCE and NUGGET set to ZERO');
	disp(' ');
	disp('************************************************************');

end;

results.iter = output.iterations;


%Finally, be sure that the nugget is not bigger than the sill.
%(This is Cressie's 'relative sill' approach)

p(2) = p(3) + abs(p(2) - p(3)) ;

results.param = p ;

results.iter = output.iterations; %Number of iterations used in FMINS