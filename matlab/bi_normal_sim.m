function bi_normal_sim(n,sims);

%INPUTS:    n = size of sample
%        sims = number of simulations


z1 = [-4:.10:4]';
z2 = z1;

zz1 = round(10*z1);

zz2 = round(10*z2);

m = length(zz1);

F = zeros(m,m); % Frequency Matrix

for s = 1:sims
    
    e = rand(n,3);
    
    e = real(e >= .5); % Converts to fair coin flips

    % E(e(i,j)) = .5 ; var(e(i,j)) = .5*(1-.5) = .25
    
    X1 = (1/n)*sum(e(:,1)+e(:,2)); 
                                    % Sample Means
    X2 = (1/n)*sum(e(:,3)+e(:,2));
    
    % EXi) = 2(.5) = 1; var(Xi) = 2*(.25)/n , i=1,2
    
    v = .50/n;
    
    Z1 = ((X1 - 1)./sqrt(v)) + .5*rand(1,1);
                                               % Standardized Means
    Z2 = ((X2 - 1)./sqrt(v)) + .5*rand(1,1);
    
    Z1 = round(10*Z1);
                              % Round to nearest zi-value
    Z2 = round(10*Z2);
    
    if Z1 > 40 % truncate Z1 if necessary
        
        Z1 = 40;
        
    elseif Z1 < -40
        
        Z1 = -40;
        
    end
    
    if Z2 > 40 % truncate Z2 if necessary
        
        Z2 = 40;
        
    elseif Z2 < -40
        
        Z2 = -40;
        
    end
      
    r1 = find(zz1 == Z1);
    
    r2 = find(zz2 == Z2);
    
    F(r1,r2) = F(r1,r2)+1.0;    
        
end

FF = zeros(m,m);
   
for i = 4:m-3 % Smooth F with an average of queen neighbors.

    for j = 4:m-3

%             if (i == 40)&(j == 40)
%                  i=i;
%             end

        FF(i,j) = (1/49)*sum(sum(F(i-3:i+3,j-3:j+3)));

    end
end

surf(z1,z2,FF);

view([110 70]) %view skewness
    
    
    
    
    
    