function W =  Weight_Table_to_Matrix(T,n)

% This program converts an ArcMap Weights Table, T, to a Weight Matrix, W, in
% sparse form. This assumes that the true dimension, n, of W is known.

% Written by T.E.Smith  12/03.2013

% Table T is assumed to be of the form;

%   r1   c1   w1
%   r2   c2   w2
%    .    .    .
%    .    .    .
%   rm   cm   wm

% where in ArcMap, the implicit column names are

%   ID   NID  Weight


% INPUTS: T = ArcMap Table
%         n = dimension of W

W = sparse(n,n);

m = size(T,1);

for i = 1:m
    
    ri = T(i,1);
    ci = T(i,2);
    wi = T(i,3);
    
    W(ri,ci) = wi;
    
end



