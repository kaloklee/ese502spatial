function choropleth_map(poly,X,R);

% This program is designed to construct simple choropleth maps using
% boundary files in polyform format.

%INPUTS: poly = n polygons in polyform format
%           X = n-vector of attribute values
%           R = m-vector of attribute ranges
%           C = m-vector of colors for each range        

Z = polyform(poly);

n = size(Z,1);

r = length(R);

% C = hot(r+1); % hot = colormap theme

% C = [hot(48);hot(40);hot(30);hot(24);hot(13);hot(2)];

C = [hot(2);hot(13);hot(24);hot(30);hot(40);hot(48)];

for  i = 1:n
    
    a = Z(i,1);
    b = Z(i,2);
    polygon = poly(a:b,:);    
    x = polygon(:,1);
    y = polygon(:,2);
    plot(x,y,'k','LineWidth',2);
    
    % now fill the polygon with a color
    
    I = find(X(i) <= R);
    
    if isempty(I)
        
        color_i = C(r,:);
        
    else
        
        color_i = C(min(I),:);
    
    end
    
    fill(x,y,color_i); % Display colored polygon
                 
    set(gca,'DataAspectRatio',[1 1 1]); % Make x,y values comparable
    
    hold on;
    
end



