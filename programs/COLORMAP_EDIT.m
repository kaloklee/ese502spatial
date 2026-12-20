%COLORMAP_EDIT is a series of notes on editing COLORMAP
%
% (1) When using colormap in a plot, you can edit the colormap display with 
%     the figure open by clicking:
% 
%     Edit -> Colormap..
% 
% (2) In the window that opens, you can double click on the end bars to reset
%     the end colors. 
% 
%    (a) Also if there are intermediate pointers combining more than one 
%        scale (such as in the colormap "hot") you can drag these pointers 
%        to reset the ranges of color variation.
%        
%    (b) Finally, you can reset "Color data min" and "Color data max". 
%        Sometimes these will help to achieve a better color gradient for 
%        contour maps,etc.
%        
% (3) Once you have decided on a good color display for your figure, you can 
%     save this display, say as "my_colormap", by using the following command:
%     
%     >> my_colormap = get(gcf,'colormap');
%     
%     Here "gcf" is a command to "get current figure" and make it an object that
%     that can be manipulated. In particular the full command gets the colormap
%     associated with the current figure and stores it in a matrix, my_colormap.
%     If you open this matrix you will see that it is a 64 x 3 matrix such as the 
%     one shown below:
% 
%        my_colormap = [0.50196            0            0
%                       0.53309            0            0
%                       0.56422            0            0
%                       0.59534            0            0
%                       0.62647            0            0
%                        0.6576            0            0
%                       0.68873            0            0
%                       0.71985            0            0
%                       0.75098            0            0
%                       0.78211            0            0
%                       0.81324            0            0
%                       0.84436            0            0
%                       0.87549            0            0
%                       0.90662            0            0
%                       0.93775            0            0
%                       0.96887            0            0
%                             1            0            0
%                             1     0.035714            0
%                             1     0.071429            0
%                             1      0.10714            0
%                             1      0.14286            0
%                             1      0.17857            0
%                             1      0.21429            0
%                             1         0.25            0
%                             1      0.28571            0
%                             1      0.32143            0
%                             1      0.35714            0
%                             1      0.39286            0
%                             1      0.42857            0
%                             1      0.46429            0
%                             1          0.5            0
%                             1      0.53571            0
%                             1      0.57143            0
%                             1      0.60714            0
%                             1      0.64286            0
%                             1      0.67857            0
%                             1      0.71429            0
%                             1         0.75            0
%                             1      0.78571            0
%                             1      0.82143            0
%                             1      0.85714            0
%                             1      0.89286            0
%                             1      0.92857            0
%                             1      0.96429            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0
%                             1            1            0];
%         
% 
%                         
%     If you look again at the colormap window, you will see that there are 64 
%     color squares. Each row of my_colormap gives information that allows the
%     color range you selected to be exactly reproduced.
%     
% (4) Now to use this colormap in a program, you can either put my_colormap in 
%     the Workspace and call it with the command:
% 
%     set(gcf,'Colormap',my_colormap);
%     
%     or you can internalize my_colormap to your program by copying the full matrix 
%     into the code and naming it as above. If it is inserted before this "set"
%     command, then this matrix will have already been defined and put into the 
%     Workspace when this command is reached.     
%     
% (5) One final point is that the matrix, my_colormap, does NOT save any changes 
%     made to "Color data min" or "Color data max". To make these changes in 
%     your program, you must use the command:
%     
%     >> caxis([min, max])
% 
%     where "min" and "max" are the values you want for "Color data min" and
%     "Color data max", respectively.
%     
%     With these commands, the colormap for the current figure plotshould
%     exactly reproduce the desired specification.
% 

