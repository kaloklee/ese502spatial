function G0 = grid_cut(G,P);

% GRID_CUT reduced grid G to those points in polygon, P.
%
% INPUTS:    G = (n x 2) reference grid
%            P = polygon in the form 
%                 [x1,y1
%                  x2,y2
%                  .
%                  .
%                  x1,y1]; last point same as first.


n = length(G);

G0 = [];

for i = 1:n
    
    x = G(i,:);
    
    if pt_in_poly(x,P) == 1
        
        G0 = [G0;x];
        
    end
    
end


