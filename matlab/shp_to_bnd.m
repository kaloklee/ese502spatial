function Z = shp_to_bnd(S);

% Converts shapefile boundaries ('S' from shaperead) to matlab boundary
% file, Z
%
% INPUTS: S = geodata structure from shaperead

Z = [];

n = size(S,1); % number of polygons in S

for i = 1:n
    
    ni = size(S(i).Lon,2)-1; %eliminate the 'NaN' row
    
    Zi = [i ni];
    
    Zi = [Zi;[S(i).Lon',S(i).Lat']];
    
    Zi(end,:) = []; %eliminate the 'NaN' row
    
    Z = [Z;Zi];
    
end