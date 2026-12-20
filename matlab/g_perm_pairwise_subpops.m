function [M,M0] = g_perm_pairwise_subpops(z,x1,x2,W,sims)

% G_PERM_PAIRWISE_SUBPOPS refines G_PERM_PAIRWISE by focusing on a particular subpopulation
% z of x1 and asking how global accessibility of this subpopulation to x2 compares with that
% of the total population x1. For example, if we consider the accessibility of population, x1, 
% shopping opportunities, x2 (say in square feet of floor space), then for say the subpopulation,
% z , of elderly (or poor, etc.)one can ask whether their accessibility is signifcantly better
% or worse than a random sample of the same size from x1 as a whole. Here we again use G* values,
% as defined by 
% 
%     G* = (z'*W*x2)/(z'*U1*U2'*x2)
% 
% for ANY nonnegative n1xn2 weight matrix, W, where Ui is an ni-column vector of ones, i = 1,2. 

%Written by: TONY E. SMITH, 5/1/06


%INPUTS: (i)       xi = ni-vector of data values for test (i = 1,2)
%        (ii)       z =  subpopulation of x1 (assumed to be INTEGER values)
%        (ii)       W = n1xn2 weight matrix of spatial relations 
%        (iii)   sims = number of simulations to be run
%
%SCREEN OUTPUT:  value and significance level of G*.
%                (example: OUT = .1 implies that there 
%                is only a 10% chance of realizing a 
%                G* value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)


n1 = length(x1);

n2 = length(x2);

U1 = ones(n1,1) ;

U2 = ones(n2,1);

M = zeros(sims,1) ;

%Compute G*(= GG)

GG = (z'*W*x2)/(z'*U1*U2'*x2) ;

M0 = GG ;

M = zeros(sims,1);

%Compute test values

for s = 1:sims
   
   z_sim = zeros(n1,1); 
   
   n = sum(z); 
   
   %Be sure n is an integer.
    
   if n ~= round(n)
       
       error('SUBPOPULATION MUST BE INTEGERS !!');
       
   end
   
   %Compute sampling distribution from x1
   
   P = cumsum(x1)/sum(x1);
   
   flag = 0;
   
   for i = 1:n
       
       ctr = 1;
       
       while flag == 0
           
           r = rand(1,1);
           
           if (r <= P(ctr))|(ctr == n1)
               
               z_sim(ctr) = z_sim(ctr) + 1;
               
               flag = 1;
               
           else
               
               ctr = ctr + 1;
               
           end
           
       end %End while
       
   end %End for
              
   %Compute G* (= GG) 

   GG = (z_sim'*W*x2)/(z_sim'*U1*U2'*x2) ;

   M(s) = GG ;
   
end

%Compute P-values for G*:

I0 = (M == M0);    

I1 = (M > M0);

S = sum(I1) + (.5)*sum(I0); %(.5 for ties)

Pval = (S + 1)/(sims + 1);

%Prepare Screen Output

disp('RELATIVE ACCESSIBILITY OF SUBPOP')
disp(' ');
disp(['G* =',num2str(M0)]);
disp(' ');
disp(['P-Value =',num2str(Pval)]);
