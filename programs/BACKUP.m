function BACKUP(W)

% This command is to be used in conjunction with SAVE to save files with a
% copy. For any File use:
%
% >> BACKUP('File.mat'); save File.mat;

old_copy = strcat('OLD_',W);

copyfile(W,old_copy);


