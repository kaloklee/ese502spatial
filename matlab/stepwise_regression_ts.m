function mdl = stepwise_regression_ts(y,X);

%This is a specialized version of STEPWISELM.M which focuses on
%backward-mixed stepwise regression, and includes general quadratic
%specifications. This allows for simple nonseparability effects as well as
%nonlinearities.

[n,k] = size(X);

%Specify initial model with all variables included

T =[eye(k),zeros(k,1)]; T = [zeros(1,k+1);T]; 

%Default settings: PEnter = 0.10, PRemove = 0.15

%Run Model:

mdl = stepwiselm(X,y,T,'Upper','quadratic','PEnter',0.10,'PRemove',0.15);