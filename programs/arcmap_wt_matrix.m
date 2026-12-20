function L = arcmap_wt_matrix(W);

%ARCMAP_WT_MATRIX takes a given weight matrix and converts it to a file
%that can be used for ArcMap applications, such as G*-stats.

%INPUT:  W = nxn weight matrix

%OUTPUT: L = list form of matrix with rows:

%         L = [1  1  w11;
%              1  2  w12;
%              ...
%              1  n  w1n;
%              2  1  w21;
%              2  2  w22;
%              ...
%              2  n  w2n;
%              ...
%              ...
%              n  1  wn1;
%              ...
%              n  n  wnn]

L = [];

n = size(W,1);

W = full(W); % nust use full matrix here

for i = 1:n
    
    I = find(W(i,:) > 0);
    
    ni = length(I);
    
    w = W(i,I);
    
    Li = [i*ones(ni,1),I',w']; 
    
    L = [L;Li];
    
end
    