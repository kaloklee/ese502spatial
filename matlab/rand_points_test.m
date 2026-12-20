function LOC = rand_points(bnd,n)

% RAND_POINT samples a single random point from a given polygon

% FUNCTIONS CALLED: pt_in_poly.m

% INPUTS: bnd = boundary file in format of 'polyform.m'
%         n = number of points to be generated
%         

% OUTPUTS: LOC = coordinates of the points
 
    Z = polyform(bnd);

   	% Define polygon
   
   	first = Z(1,1) ;
   	last = Z(1,2) ;
   
   	P = bnd(first:last,:) ; 
   
   	% Define containing rectangle
   
   	Mn = min(P) ; 
   	Mx = max(P) ;
   
   	x0 = Mn(1) ;
   	y0 = Mn(2) ;
   	x1 = Mx(1) ;
   	y1 = Mx(2) ;
    
    LOC = zeros(n,2);
   
   	% Generate point
   
    for i = 1:n
        
        kk = 0 ;

        counter = 1;

        while kk == 0 ;

             r = rand(1);

             x = x0 + r*(x1 - x0) ;

             r = rand(1);            

             y = y0 + r*(y1 - y0) ;

            if pt_in_poly_test([x,y],P) == 1

                LOC(i,:) = [x,y] ;

                kk = 1;

             end %end if

             % Check to avoid infinite cycles

             counter = counter + 1;

             if (kk == 0)&(counter == 100)

                error('looping error') 

             end	         

          end %end point generation
          
    end %end point generation
    
    %PLOT POINTS
    
    poly_plot(bnd,LOC);

   
      
         
         