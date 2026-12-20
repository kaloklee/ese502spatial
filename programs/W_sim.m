function W = W_sim(n,p)

%Simulates sparse binary symmetric Weight matrices with density, p.

R = rand(n,n);

R = real(R <= p); %produces binary matrix with density p

T = tril(R); %take lower triangular part

R = T + T'; %symmetrize

R = real(R > 0); %Converts to zero-one

W = R - diag(diag(R)); %remove diagonal



