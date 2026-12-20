% COLUMB_SAR % 

% An SAR printout for the Columbus Data 

% Must have Columbus.mat in workspace

vnames = strvcat('income','house_val');

sar(y,X,W,vnames);