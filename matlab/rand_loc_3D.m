function LOC = rand_loc_3D(B,n)

% RAND_LOC_3D locates N point randomly in a box, 

%  B = [x_min,x_max,y_min,y_max,z_min,z_max]

b_min = [x_min,y_min,z_min]';

b_max = [x_max,y_max,z_max]';

LOC = b_min + rand(3,n)*(b_max - b_min);

