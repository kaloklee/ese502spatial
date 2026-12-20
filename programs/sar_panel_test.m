function [b,v,rho] = sar_panel_test(y,X,W,T,M,E);

%This version of SAR_PANEL is for test simulations

dbstop if error;

dbstop if warning;

%Make dimension vector N

N = zeros(M,1);

for m = 1:M
    
    N(m) = size(W{m},1);
    
    W{m} = sparse(W{m}); %Be sure that matrices are sparse
    
end

n = sum(N);  %total number of locations

k = size(X{1,1},2); %number of explanatory variables

%Initial OLS estimation, b0, of beta

Z = zeros(k);

z = zeros(k,1);

for m = 1:M
    
    for t = 1:T
        
        Z = Z + X{m,t}'*X{m,t};
        
        z = z + X{m,t}'*y{m,t};       
       
   end
   
end
        
b0 = inv(Z)*z ;

%make residual e-cell

e = cell(M,T);

var0 = 0;

for m = 1:m
    
    for t = 1:T
        
        e{m,t} = y{m,t} - X{m,t}*b0;
        
        var0 = var0 + e{m,t}'*e{m,t};
        
    end 
    
end

var0 = (1/(n*T))*var0 ; %OLS error variance

%Eigen values
   
val = cell2mat(E);

v0 = min(val);

v1 = max(val);  

low = (1/v0) + .000001;

high = (1/v1) - .000001;

B = cell(M);

%Estimate rho and beta

criterion = .0001; %internal convergence critirion
itermax = 100;     %internal iteration limit
converge = 1;

iter = 1;
r0 = 2/v1; %initialize rho at large value

while (converge > criterion & iter < itermax) 
    
    %The strategy here is to fix beta and solve for rho, then fix rho
    %and solve for beta. So fminbnd is used many times.
   
    rho = fminbnd('sar_panel_lik',low,high,[],low,high,E,W,N,n,M,T,e) ;
   
    % Make B-cell
    
    for m = 1:M
        
        B{m} = eye(N(m)) - rho*W{m,t};
        
    end

    % Make b
    
    Z = zeros(k);

    z = zeros(k,1);

    for m = 1:M
    
        for t = 1:T
        
            Z = Z + X{m,t}'*B{m}'*B{m}*X{m,t};
        
            z = z + X{m,t}'*B{m}'*B{m}*y{m,t};       
       
        end
   
    end
        
    b = inv(Z)*z ;
    
	% Make e 
	
    for m = 1:m
    
        for t = 1:T
            
            e{m,t} = y{m,t} - X{m,t}*b;
                        
        end 
    
    end
        
    converge = max(abs([b;rho] - [b0;r0]));

	b0 = b ;   %reinitialize for next iteration
    r0 = rho;

	iter = iter + 1;
    
end %end estimation loop

if (iter == itermax)
   
   error('No convergence within 100 iterations');
   
end
   

% Make v

v = 0;

for m = 1:M
    
    for t = 1:T
        
        v = v + e{m,t}'*B{m}'*B{m}*e{m,t};
        
    end
    
end  

v = v/(n*T);


