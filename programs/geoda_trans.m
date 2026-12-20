function W = GEODA_trans(X)

% GEODA_TRANS takes a weight matrix in GEODA form and transforms to a
% sparse W.
%
% Written by T.E.SMITH 9/29/08
%
% NOTE: To use this program, you must first import the GEODA .GAL file into
% EXCEL, and be sure that all nonzero elements are displayed in the right
% columns. Then delete the top row (containing the number of polygons) and
% save as an .XLS file. This can be read into MATLAB, and will produce a
% matrix with each empty space replaced by "NaN". The following program
% assumes that the input matrix, X, is in this form. 

% First check that every other row starts with polygon number

dbstop if error

N = size(X,1); 

ctr = 1;

for i = 1:2:N-1
    
    if ~(X(i,1) == ctr)
        
        error(['Polygon ',num2str(ctr),' has a double row']);
        
    end
    
    ctr = ctr + 1;
    
end

n = size(X,1)/2 ;  % Number of polygons in X

k = size(X,2);

W = zeros(n,n);

for i = 1:n    
       
    for j = 1:k
        
        h = X(2*i,j);
        
        if ~isnan(h)
            
            W(i,h) = 1;
            
        end
        
    end
    
end

W = sparse(W);


    