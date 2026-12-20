function BND = amy_bnd();

%AMY_BND converts AMY files to bnd files

n = size(X,1);

BND = [];

poly = 1;

for i = 1:n    
    
    if i == 1
        
        BND = [BND;[poly 0];X(i,2:3)];         
               
        place = 1;
        
        num = 1;
           
    elseif (i > 1)&(X(i,1) == 1)
        
        BND(place,:) = [poly num];
        
        BND = [BND;[0 0]];
        
        place = size(BND,1);
        
        BND = [BND;X(i,2:3)];
        
        poly = poly + 1;
        
        num = 1;
        
               
    else
        
        BND = [BND;X(i,2:3)];
        
        num = num + 1;
        
    end
    
end

BND(place,:) = [poly num]; %label final polygon