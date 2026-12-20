function bdy = BND2BDY(bnd)

% BND2BDY takes a .BND (SpaceStat)format boundary file and 
%         converts it to a .BDY (Infomap) format.
%
% FUNCTIONS USED: polyform.m


% Written by T.E.SMITH, 1/3/00


% INPUT: bnd = (n:2) boundary file of the form:
%
%          [1   n1
%           x11 y11 
%           x12 y12
%           .
%           .
%           x11 y11
%           2   n2
%           x21 x22
%           .
%           .
%           .
%           k   nk
%           xk1 yk1
%           .
%           .
%           xk1 yk1]

% OUTPUT: bdy = (n:2) boundary file of the form:
%
%          [n1   
%           x11 y11 
%           x12 y12
%           .
%           .
%           x11 y11
%           n2
%           x21 x22
%           .
%           .
%           .
%           nk
%           xk1 yk1
%           .
%           .
%           xk1 yk1]

n = length(bnd(:,1));

Z = polyform(bnd);

k = length(Z(:,1));  % Number of polygons

