%OPTIMIZATION_PROCEDURES lists the procedures for setting and getting
%parameters for FMINSEARCH


% To create an options structure containing all defauts for FMINSEARCH use:

opts = optimset('fminsearch');

% You can then access an option as follows

max_val = optimget(opts,'MaxFunEvals');

% To access the actual number of evaluations used use the output:

[z,fval,exitflag,output] = fminsearch( .. ) ;

iterations = output.iterations;

