function dist = great_circle(lat1,lon1,lat2,lon2)

%GREAT_CIRCLE calculates great circle distance in miles from decimal-degree
%coordinates.

%EXAMPLE: From San Francisco [37.68,-122.308] to New York [40.670,-73.944]
% 
% dist = great_circle(37.68,-122.308,40.670,-73.944)
% 
% dist = 2566.1 (miles)


d = distance('gc',[lat1,lon1],[lat2,lon2])

dist = distdim(d,'deg','miles')



