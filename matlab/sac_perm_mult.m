function sac_perm_mult(z,W,N,options)

% SAC_PERM_MULT performs a random-permutation test of Spatial 
% Autocorrelation (SAC) for a given set of residuals
% using Moran's I as well as the least-squares estimate 
% of rho, and the product-moment correlation statistic, r.
% Here "MULT" means that there is an option for using up to three
% different weight matrices.
%
% Written by: TONY E. SMITH, 9/29/08
%
% INPUTS: (i)    z = nx1 vector of data values for test
%        (ii)    W = nxn weight matrix of spatial relations
%        (iii)   N = number of simulations to be run
%
%          options = optional structure with:
%
%             options.W1 = a second weight matrix to use for the test
%             options.W2 = a third weight matrix to use for the test
%
% SCREEN OUTPUTS: (1) Table showing the range (MIN,MAX) of random sample 
%                     values for each of the four indices (I, rho, r). 
%                 (2) Table of actual (I, rho, r) values for data
%                     listing significance (P-value) for each index.
%                     Low values of "SIG" indicate the presence of 
%                     significant spatial autocorrelation.
%
% NOTES: (i) For sake of generality, data z is transformed to deviation form. 
%       This is not necessary for OLS residuals (which already sum to zero)
%       But is necessary for other types of data.
%        
%       (ii) If ties occur, .5 is added to the order counts, thus placing the 
%       ranking of the observed value in the middle of all tied values

n = size(W,1);

W1_flag = 0;

W2_flag = 0;

if exist('options') % parse user input options
    
    fields = fieldnames(options);
    
    nf = length(fields);
    
    for i=1:nf
        
        if strcmp(fields{i},'W1') 
            
            W1 = options.W1;
            
            W1_flag = 1;
            
            if ~(size(W1,1) == n) %check dimensions
                
                error('W1 must have the same dimension as W');
                
            end
            
        elseif strcmp(fields{i},'W2') 
            
            W2 = options.W2;
            
            W2_flag = 1; 
            
            if ~(size(W2,1) == n) %check dimensions
                
                error('W2 must have the same dimension as W');
                
            end
                 
        end;
        
   end;
   
end

z = z - mean(z);  %Put z in deviation form 

%Compute Initial Stats

a0 = n/sum(sum(W));

I0 = a0*(z'*W*z)/(z'*z) ;

rho_0 = (z'*W*z)/(z'*W'*W*z) ;

r_0 = (z'*W*z)/(norm(z)*norm(W*z)) ;

Cnt = zeros(3,1); %vector of counts

MIN = (10^6)*ones(1,3);  % Initialize range values

MAX = -MIN;

if W1_flag == 1
    
    a1 = n/sum(sum(W1));
    
    I1 = a1*(z'*W1*z)/(z'*z);
    
    rho_1 = (z'*W1*z)/(z'*W1'*W1*z) ;

    r_1 = (z'*W1*z)/(norm(z)*norm(W1*z)) ;
    
    Cnt1 = zeros(3,1); %vector of counts
    
    MIN_1 = (10^6)*ones(1,3);  % Initialize range values

    MAX_1 = -MIN_1;
    
end

if W2_flag == 1
    
    a2 = n/sum(sum(W2));
    
    I2 = a2*(z'*W2*z)/(z'*z);
    
    rho_2 = (z'*W2*z)/(z'*W2'*W2*z) ;

    r_2 = (z'*W2*z)/(norm(z)*norm(W2*z)) ;
    
    Cnt2 = zeros(3,1); %vector of counts
    
    MIN_2 = (10^6)*ones(1,3);  % Initialize range values

    MAX_2 = -MIN_2;
    
end


%Compute test values

h = waitbar(0,'Start Simulations...');

for i = 1:N
   
   %Compute random permutation of locations
   
   P = randperm(n); %MatLab Routine
   
   %Compute Stats
   
   zi = z(P);
   
   Ii = a0*(zi'*W*zi)/(zi'*zi) ;
   
   rho = (zi'*W*zi)/(zi'*W'*W*zi) ;

   r = (zi'*W*zi)/(norm(zi)*norm(W*zi)) ;
    
   MIN = min([Ii,rho,r],MIN);
   
   MAX = max([Ii,rho,r],MAX);   
   
   
   if Ii > I0  %compare Moran values
       
       Cnt(1) = Cnt(1) + 1;
       
   elseif Ii == I0
           
       Cnt(1) = Cnt(1) + .5;
       
   end
    
   if rho > rho_0  %compare rho values
       
       Cnt(2) = Cnt(2) + 1;
       
   elseif rho == rho_0
           
       Cnt(2) = Cnt(2) + .5;
       
   end
           
   if r > r_0  %compare correlation values
       
       Cnt(3) = Cnt(3) + 1;
       
   elseif r == r_0
           
       Cnt(3) = Cnt(3) + .5;
       
   end
   
   if W1_flag == 1
       
       I = a1*(zi'*W1*zi)/(zi'*zi) ;
   
       rho = (zi'*W1*zi)/(zi'*W1'*W1*zi) ;

       r = (zi'*W1*zi)/(norm(zi)*norm(W1*zi)) ;

       MIN_1 = min([I,rho,r],MIN_1);

       MAX_1 = max([I,rho,r],MAX_1);   


       if I > I1  %compare Moran values

           Cnt1(1) = Cnt1(1) + 1;

       elseif I == I1

           Cnt1(1) = Cnt1(1) + .5;

       end

       if rho > rho_1  %compare rho values

           Cnt1(2) = Cnt1(2) + 1;

       elseif rho == rho_1

           Cnt1(2) = Cnt1(2) + .5;

       end

       if r > r_1  %compare correlation values

           Cnt1(3) = Cnt1(3) + 1;

       elseif r == r_1

           Cnt1(3) = Cnt1(3) + .5;

       end
       
   end %end W1
   
   if W2_flag == 1
       
       I = a2*(zi'*W2*zi)/(zi'*zi) ;
   
       rho = (zi'*W2*zi)/(zi'*W2'*W2*zi) ;

       r = (zi'*W2*zi)/(norm(zi)*norm(W2*zi)) ;

       MIN_2 = min([I,rho,r],MIN_2);

       MAX_2 = max([I,rho,r],MAX_2);   


       if I > I2  %compare Moran values

           Cnt2(1) = Cnt2(1) + 1;

       elseif I == I2

           Cnt2(1) = Cnt2(1) + .5;

       end

       if rho > rho_2  %compare rho values

           Cnt2(2) = Cnt2(2) + 1;

       elseif rho == rho_2

           Cnt2(2) = Cnt2(2) + .5;

       end

       if r > r_2  %compare correlation values

           Cnt2(3) = Cnt2(3) + 1;

       elseif r == r_2

           Cnt2(3) = Cnt2(3) + .5;

       end
       
   end %end W1
   
   waitbar(i/N)
   
end %end for

close(h)

%Construct P-value

P_vals = (Cnt+1)/(N+1); %add one to Cnt [so Cnt(i)=0 yields Pi = 1/(n+1)]

C = zeros(3,2);

C(:,1) = [I0,rho_0,r_0]';

C(:,2) = P_vals;
   
%MAKE SCREEN OUTPUT
    
%Make Value-Range Display
   
info.cnames = strvcat('Moran','rho','corr');
info.rnames = strvcat('INDEX','MAX','MIN');
  
mat(1,:) = MAX;
mat(2,:) = MIN;

disp(' ');
disp('SPATIAL AUTOCORRELATION TEST RESULTS FOR W')
disp(' ');
disp('RANGE OF RANDOM-PERMUTATION INDEX VALUES:');
disp(' ');

mprint_new(mat,info) %Display Regression Results

%Make Table of Results

info.rnames = strvcat('INDEX','Moran','rho','corr');
info.cnames = strvcat('VALUE','SIGNIF');
  
disp(' ');
disp('TABLE OF SIGNIFICANCE LEVELS:');
disp(' ');

mprint_new(C,info) %Display Regression Results

if W1_flag == 1    
    
    %Construct P-value

    P_vals = (Cnt1+1)/(N+1); %add one to Cnt [so Cnt(i)=0 yields Pi = 1/(n+1)]

    C = zeros(3,2);

    C(:,1) = [I1,rho_1,r_1]';

    C(:,2) = P_vals;

    %MAKE SCREEN OUTPUT
    % Make Value-Range Display

    info.cnames = strvcat('Moran','rho','corr');
    info.rnames = strvcat('INDEX','MAX','MIN');

    mat(1,:) = MAX_1;
    mat(2,:) = MIN_1;

    disp(' ');
    disp('SPATIAL AUTOCORRELATION TEST RESULTS FOR W1')
    disp(' ');
    disp('RANGE OF RANDOM-PERMUTATION INDEX VALUES:');
    disp(' ');

    mprint_new(mat,info) %Display Regression Results

    %Make Table of Results

    info.rnames = strvcat('INDEX','Moran','rho','corr');
    info.cnames = strvcat('VALUE','SIGNIF');

    disp(' ');
    disp('TABLE OF SIGNIFICANCE LEVELS:');
    disp(' ');

    mprint_new(C,info) %Display Regression Results
    
end

if W2_flag == 1    
    
    %Construct P-value

    P_vals = (Cnt2+1)/(N+1); %add one to Cnt [so Cnt(i)=0 yields Pi = 1/(n+1)]

    C = zeros(3,2);

    C(:,1) = [I2,rho_2,r_2]';

    C(:,2) = P_vals;

    %MAKE SCREEN OUTPUT
    % Make Value-Range Display

    info.cnames = strvcat('Moran','rho','corr');
    info.rnames = strvcat('INDEX','MAX','MIN');

    mat(1,:) = MAX_2;
    mat(2,:) = MIN_2;

    disp(' ');
    disp('SPATIAL AUTOCORRELATION TEST RESULTS FOR W2')
    disp(' ');
    disp('RANGE OF RANDOM-PERMUTATION INDEX VALUES:');
    disp(' ');

    mprint_new(mat,info) %Display Regression Results

    %Make Table of Results

    info.rnames = strvcat('INDEX','Moran','rho','corr');
    info.cnames = strvcat('VALUE','SIGNIF');

    disp(' ');
    disp('TABLE OF SIGNIFICANCE LEVELS:');
    disp(' ');

    mprint_new(C,info) %Display Regression Results
    
end


    
    


