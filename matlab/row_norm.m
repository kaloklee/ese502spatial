%ROW_NORM computes the row normalization of a nonnegative matrix

function OUT = row_norm(W)

%INPUT: W = nonnegative matrix (can be full or sparse)

%OUT = row-normalized W in sparse form 

% NOTE: If W(i,:)is identically zero, then so is OUT(i,:)

W = sparse(W);

z = sum(W');

I = find(z ~= 0);

z(I) = z(I).^(-1); %invert all non-zero sums

Diag = sparse(diag(z));

W = Diag*W; %sparse normalized W

OUT = W;



