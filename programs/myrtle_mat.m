function MAT = myrtle_mat()

% Myrtle matrix for Assignment 2

L = [L1;L2]; 
n = size(L,1); 
DIST = distance_mat(L); 
DD = DIST + 10*eye(n); 
D0 = DD(1:49,:); 
D3 = (D0 <= 3); 
rows = find(sum(D3')); 
D3 = D3(rows,:); 
v1 = sum(D3'); 
D3 = D3(:,50:end); 
v2 = sum(D3'); 
MAT = [rows',v1',v2'];