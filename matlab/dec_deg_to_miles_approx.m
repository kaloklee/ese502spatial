function distance = dec_deg_to_miles_approx(x,y)

% This version is an approximation that is very good up to 20 miles (error
% within 200 feet). At 50 miles it is still accurate to within 500 feet.

%INPUTS: x = (x1,x2) = [lon1,lat1] in decimal degrees
%        y = (y1,y2) = [lon2,lat2] in decimal degrees

%%EXAMPLE: From: San Francisco (x = [-122.308,37.68]) 
%            To: New York (y = [-73.944,40.670])
% 
% dist = great_circle(x,y)
% 
% dist = 2565.9 (miles)

    
lon1 = x(1);
lon2 = y(1);
lat1 = x(2);
lat2 = y(2);

z1 = 69.1 * (lat2 - lat1);
z2 = 69.1 * (lon2 - lon1) * cos(lat1/57.3); 

distance = sqrt(z1^2 + z2^2);
        

