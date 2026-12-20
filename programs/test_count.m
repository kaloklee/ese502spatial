row = 1;

z = 10;

while z ~= 0
   
   z = X(row,1) - 42;
   
   row = row + 1;
   
   if row == length(X(:,1))
      
      error('not found')
      
   end
   
   
end
