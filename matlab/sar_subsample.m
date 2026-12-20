function [y0,X0,W0,E0] = sar_subsample(y,X,W,T,M,p)

%SAR_SUBSAMPLE is designed to take subsamples of data from SAR_PANEL

%INPUTS: (i) (y,X,W,T,M) full data set for sar_panel
%        (ii) p = fraction for subsample [0 < p < 1]

%Compute samples sizes and rows for each city

R = cell(1,1);

W0 = cell(M,1);

E0 = cell(M,1);

for i = 1:M
    
    mi = length(y{i,1}); %number of tracts in city i
    
    si = ceil(mi*p);  %sample size for city i 
    
    list = randperm(mi);
    
    R{i} = sort(list(1:si)); %rows to be used for subsample i
    
end

y0 = y;  %initialize new cell structures

X0 = X;

W0 = W; 

for i = 1:M
    
    for t = 1:T
    
        I = R{i};
        
        y0{i,t} = y{i,t}(I);
        
        X0{i,t} = X{i,t}(I,:);
        
    end
    
    W0{i} = W{i}(I,I);
    
    E0{i} = real(eig(W0{i}));
    
end
        
        
        
       


    
   
    
    



