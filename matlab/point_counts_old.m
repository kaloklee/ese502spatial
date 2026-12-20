function C = point_counts(L0,L1,D)

%POINT_COUNTS counts the number of points in pattern L1 that are with
%distance d of each reference point in pattern L0, for each of a set 
% of distance values D;

%INPUTS: L0  = n0 x 2 matrix of reference locations (xi,yi)
%        L1  = n1 x 2 matrix of data locations (xi,yi)
%         D  = vector of distances {d1 < d2 < .. <dk}

%OUTPUT:  C  = n x k matrix of point counts C(ij) = no. of points
%              in L1 within distance dj of ref point i.

%First merge and sort both sets of points by coordinates

n0 = size(L0,1);

X0 = [L0(:,1),[1:n0]',zeros(n0,1)];

Y0 = L0(:,2);

%Y0 = [L0(:,2),[1:n0]',zeros(n0,1)];

n1 = size(L1,1);

X1 = [L1(:,1),[1:n1]',ones(n1,1)];

Y1 = L1(:,2);

X = [X0;
     X1];
 
%Y = [Y0;
%     Y1];
 
X = sortrows(X,1);

n = size(X,1);

%Y = sortrows(Y,1);

%Now X contains all points sorted by x-coords, where the second column
%records original row numbers in X0 and X1, and the third column identifies
%data points (1) from reference points (0). Y does the same for all points 
%sorted by y-coords.

k = length(D);

C = zeros(n0,k); %initialize counts matrix 

Dmax = D(k); %define largest radius to be considered.

I = find(X(:,3) == 0);  %Find row numbers of reference points

if n0 ~= length(I)
    
    error('not all reference points found');
    
end

for ctr = 1:n0
    
    i = I(ctr);  %row number in X of ref point number == ctr.
    
    %First find furthest point above i (includes other ref pts.)
    
    flag = 0;
    
    j = 1;
    
    while flag == 0; 
        
        if i - j <= 0;
            
            x_first = 1;
            
            flag = 1; %stop
            
        elseif X(i,1) - X(i-j,1) >= Dmax
            
            x_first = i - j;
            
            flag = 1; %stop
            
        else
            
            j = j + 1;
            
        end
        
    end %End while
        
    flag = 0;
    
    j = 1;
    
    %Next find furthest point below i (includes other ref pts.)
    
    while flag == 0; 
        
        if i + j >= n;
            
            x_last = n;
            
            flag = 1; %stop
            
        elseif X(i+j,1) - X(i,1) >= Dmax
            
            x_last = i + j;
            
            flag = 1; %stop
            
        else
            
            j = j + 1;
            
        end
        
    end %End while
    
    %Now narrow these to acceptable y_coords:
    
    Xi = X(x_first:x_last,:);
    
    i0 = X(i,2); %Row number of i in L0
    
    I1 = find(Xi(:,3) == 1);
    
    I2 = Xi(I1,2); %contains row numbers in L1 of data pts with x-coord near i.
    
    n2 = length(I2);
    
    YY1 = [Y1(I2),I2]; %keep record of rows I2 
    
    Ii = find(abs( Y1(I2)-ones(n2,1)*Y0(i0) ) <= Dmax);
    
    I_i = YY1(Ii,2); %contains rows of Y1 with candidate data points
    
    %Now compute distance vector for i and count points
    
    ni = length(I_i);
    
    dist = sqrt(sum(((L1(I_i,:)-ones(ni,1)*L0(i0,:)).^2)')');
    
    for i = 1:ni
        
        flag = 0;
        
        if dist(i) > Dmax
            
            flag = 1; %point i out of range
            
        else 
            
           j = 1;
           
           while flag == 0  
               
               if dist(i) <= D(j); %found smallest positive count
                   
                   C(i0,j:k) = C(i0,j:k) + 1; % add one to all larger dist counts
                   
                   flag = 1;  %stop
                   
                else
                    
                    j = j + 1;
                    
                end %End if 
                
            end %End while
            
        end %End if
        
    end %End for 1 = 1:ni    
   
    
end %End Main Loop
        
        
    
    




