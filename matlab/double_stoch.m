function Ws = double_stoch(W);

% This function produces a doubly stochastic version, Ws, of a given weight
% matrix, W.
%
% NOTE 1: This may cycle and not converge.
% NOTE 2: May converge to non-bistochastic matrices for which W = R*W*R.
%
% Example 1: W = [0 0 0 a 0
%                0 0 1 0 0
%                0 1 0 0 0   with a = 1/sqrt(2)
%                a 0 0 0 a
%                0 0 0 a 0]
%
% Example 2: W = [0 0 a 0
%                 0 0 a 0
%                 a a 0 a   with a = 1/sqrt(3)
%                 0 0 a 0]

del = 10^(-8);

flag = 1;

W0 = W;

ctr = 1;

while flag == 1
    
    R = (diag(sum(W0,2)))^(-1/2);
    
    Ws = R*W0*R;
    
    W_diff = max(max(abs(Ws-W0)));  
        
    if W_diff < del
        
        flag = 0;
        
    end
    
    ctr = ctr + 1;
    
    if ctr == 1000
        
        flag = 0;
        
        disp('1000 iterations reached');
        
    end
%  %******************** 
%     if ctr > 300
%         
%         Ws = Ws
%         
%         pause;
%         
%     end
%  %********************
 
    W0 = Ws;
    
    
end
