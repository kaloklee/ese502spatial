
function out = st_plot(DAT)

%ST_PLOT plots out positive residual of cdf and upper envelope 
%for output of st_env.

%Written by: TONY E. SMITH, 2/9/98
%
%INPUTS: DAT = cell(1x5) with 
%             (a) DAT{1} = matrix of cdf's 
%             (b) DAT{2} = upper cdf 
%             (c) DAT{3} = lower cdf
%             (d) DAT{4} = vector of distances
%             (e) DAT{5} = vector of times.
%
%OUTPUT: plot of positive residuals .

CDF = DAT{1} ;
U   = DAT{2} ;
L   = DAT{3} ;
D   = DAT{4} ;
T   = DAT{5} ;

Z = zeros(size(CDF));

pos = max(Z, CDF - U)  ; 

surf(D,T,pos) ; 

%view([-80 40]) %view for epidemic

view([110 70]) %view for lymphoma

%colormap cool 


%Type 'help graph3d' and look under 'Color maps" for further options

%use colormap([1 1 1]) to remove all colors

%colormap white
 colormap hot
