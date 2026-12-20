function pts = pt_in_poly_plot(N,poly);

%PT_IN_POLY_PLOT constructs N random points in poly and plots them.

%INPUTS:    N = number of points to generate
%        poly = polygon in the form 
%                 [x1,y1
%                  x2,y2
%                  .
%                  .
%                  x1,y1]; last point same as first.

%GOOD EXAMPLE:  poly = [-1 -1
%                        1  0
%                       -1  1
%                        0  2
%                        2  1
%                        2 -1
%                        0 -2
%                       -1 -1];

if size(poly,2) ~= 2
    
    error('poly must be nx2 matrix');
    
end


%Form bounding box

v = min(poly);
xmin = v(1);
ymin = v(2);

v = max(poly);
xmax = v(1);
ymax = v(2);

pts = zeros(N,2);

for i = 1:N
    
    flag = 0;
    
    ctr = 1;
    
    while flag == 0
        
        x0 = xmin + rand(1,1)*(xmax - xmin);
    
        y0 = ymin + rand(1,1)*(ymax - ymin);
        
        x = [x0,y0];
        
        %hit = pt_in_poly_old(x,poly);
        
        hit = pt_in_poly(x,poly);
        
        if hit == 1
            
            pts(i,:) = x;
            
            flag = 1;
            
        end
        
        ctr = ctr + 1;
        
        if ctr > 100
            
            error('appears to be infinite loop');
            
        end
        
    end %end while
    
end %end construction loop

%plot results

x = poly(:,1);

y = poly(:,2);

plot(x,y); %plot polygon

hold on;

x = pts(:,1);

y = pts(:,2);

plot(x,y,'r.'); %plot points

    
    
    
    