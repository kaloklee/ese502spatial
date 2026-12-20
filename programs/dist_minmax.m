function [Dmin,Dmax] = dist_minmax(L1,L2)

% DIST_MINMAX computes the minimum and maximum distance between 
% a given pair of point patterns. This is useful in constructing
% a reasonable array of distance values, D, to use in analyzing
% relations between these patterns.

D = dist_pairwise(L1,L2);

Dmin = min(min(D));

Dmax = max(max(D));