function poly_plot_quiet(poly,L)

%POLY_PLOT removes polyform info and plots multiple polygons. It
%uses polyform_quiet and doesn't check sequential numbering of 
%polygons

%INPUTS: poly = polygons in polyform format
%           L = option point pattern

Z = polyform_quiet(poly);

n = size(Z,1);

for  i = 1:n
    
    a = Z(i,1);
    b = Z(i,2);
    polygon = poly(a:b,:);    
    x = polygon(:,1);
    y = polygon(:,2);
    plot(x,y,'k');
    hold on;
end
 
if nargin == 2
    
    plot(L(:,1),L(:,2),'r.','MarkerSize',18);
    
end