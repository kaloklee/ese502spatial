function MAT = mat_NaN(M,val)

%MAT_NaN applies "find" to a matrix, M, and converts all cells with "val"
%to NaN.

[I,J] = find(M == val);

n = length(I);

MAT = M;

for i = 1:n
    
    MAT(I(i),J(i)) = NaN;
    
end

