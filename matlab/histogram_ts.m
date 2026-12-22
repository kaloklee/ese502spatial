function h = histogram_ts(data,nbins)

% This program calls histogram.m with appropriate default formats.
%
% INPUTS: data = data to be binned
%         nbins = number of bins

h = histogram(data,nbins,'FaceColor','y','LineWidth',.8);

hold on;

% The final line completes the histogram bars in the same linewidth.

plot([h.BinLimits],[0 0],'k','LineWidth',.8); 