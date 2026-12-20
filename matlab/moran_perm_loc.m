function MP = moran_perm_loc(z,W,sims)


% MORAN_PERM_LOC is a local version of G_PERM that performs random-permutation
% tests of local G* (henceforth called G) stats at EACH location, where Gi is 
% defined to be
%
%     Mi = (W(i,:)*z)/(z'*z
%
% for ANY nonnegative weight matrix (usually with nonzero diagonal
% elements). 

% NOTE: Unlike point pattern analysis,these random permutations include the
% value at location, i, as well as all other locations. This is done to
% reflect the fact that the value, z(i), at i is a critical part of the
% accessibility calculations. If it were held fixed then it would not
% contribute to the significance (or lack of significance of the Gi value
% (since all simulations would include the same value at i).

%Written by: T.E.SMITH  4/27/07

%INPUTS: (i)    z = Nx1 vector of data values for test
%        (ii)   W = NxN weight matrix of spatial relations 
%        (iii)  sims = number of simulations to be run
%
%OUTPUTS:  GP  = Nx2 matrix with the value and significance
%                level (Gi,Pi) of Gi at each location i = 1:N.
%               (example: Pi = .1 implies that there 
%                is only a 10% chance of realizing a 
%                Gi value as high as the observed 
%                value in a random permutation of the
%                given values over locations.)
%         


%rand('seed',312453);

N = length(z);

K = zeros(N,2) ;

GP = zeros(N,2) ;

C = ones(N,1) ; %start counts with observed 

if ~issparse(W)
    W = sparse(W);  % Be sure W is sparse
end

%Compute Gi values

zz = z'*z;

MP(:,1) = z.*(W*z)/zz;


%Compute PERMUTATIONS

for s = 1:sims      
                
    % P = randperm(N); %MatLab Routine
    
    R = rand(N,1);
    
    [~,I] = sort(R);  % Train's trick
    
    %Compute new data vector

    zs = z(I) ;

    %Compute Gi values for sims

     Ms = zs.*(W*zs)/zz;

     C =  C + real(Ms >= MP(:,1))  ; %adds one whenever Ms(i) >= MP(i,1);

    %disp(['sim = ',num2str(s)]);  %screen record

end %end permutations     


% Compute P-Values

prob = C/(sims + 1);

MP(:,2) = prob ;













