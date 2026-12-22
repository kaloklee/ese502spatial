function [d0,D] = clust_sim_3D(Pts,N)

% CLUST_SIM_3D tests for clustering of Pts = (x,y,z) in their bounding box, based on
% N random samples.

% INPUTS:  Pts = [xi,yi,zi : i = 1,..,n]
%            N = number of simulations

% Mean Nearest Neighbor Distance in Pts

[Nan, dist] = knnsearch(Pts,Pts,'k',2); % first nn is always zero

d0 = mean(dist(:,2));


% Make box

b_min = min(Pts)'; % b_min = [x_min,y_min,z_min]';

b_max = max(Pts)'; % b_max = [x_max,y_max,z_max]';

D = zeros(N,1);

N0 = zero; % number of samples <= do

for sim = 1:N
   
   % Simulate point pattern
   
   locs = b_min + rand(3,n)*(b_max - b_min);

	%Construct Nearest-Neighbor Distances

    [Nan, dist] = knnsearch(locs,locs,'k',2); % first nn is always zero
    
     d = mean(dist(:,2));
     
     D(i) = d;
     
     if d <= d0
         
         N0 = N0 + 1:
         
     end
     
end
     
disp(' ');     
disp(['Clustering Pval = ',num2str(N0/N)]);   
    
	
 
    
    
    
    
    
    
    
