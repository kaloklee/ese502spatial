function poly_plot(poly,L)

%POLY_PLOT removes polyform info and plots multiple polygons, and also an
%optional point pattern, L.

%INPUTS: poly = polygons in polyform format

Z = polyform(poly);

n = size(Z,1);

for  i = 1:n
    
    a = Z(i,1);
    b = Z(i,2);
    polygon = poly(a:b,:);    
    x = polygon(:,1);
    y = polygon(:,2);
    plot(x,y,'k','LineWidth',2); % This connects consequtive points.
    hold on;
    
    set(gca,'DataAspectRatio',[1 1 1]);   
  
end

% % Make proper axis bounds
% 
% del_x = (max(x) - min(x))/10;
% 
% del_y = (max(y) - min(y))/10;
% 
% del = max([del_x,del_y]);
% 
% xmin = min(x)-del;
% xmax = max(x)+del;
% ymin = min(y)-del;
% ymax = max(y)+del;
%    
% axis([xmin xmax ymin ymax]);

% plot points

if nargin == 2
    
    plot(L(:,1),L(:,2),'r.','MarkerSize',15);
    
end
    