%ROW_NORM computes the row normalization of a nonnegative matrix

function OUT = row_norm(W)

%INPUT: W = nonnegative matrix (can be full or sparse)

%OUT = row-normalized W in sparse form 

% NOTE: If W(i,:)is identically zero, then so is OUT(i,:)

W = sparse(W);

[r,c] = size(W);

u = ones(c,1);

z = W*u ;

I = find(z ~= 0);

rr = length(I);

WW = W(I,:);  %Eliminate zero rows from W

WW = inv(diag(WW*u))*WW;

OUT = sparse(r,c);  % sparse r:c zero matrix

OUT(I,:) = WW;



