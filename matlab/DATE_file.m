%DATE_file (for racoon data)

T = LT(:,3);
n = length(T);
TT = '1/1/2002';
for i = 2:n
    if T(i) <= 12
        TT = strvcat(TT,['1/',num2str(i),'/2001']);
    elseif T(i) <= 24
        TT = strvcat(TT,['1/',num2str(T(i)-12),'/2002']);
    elseif T(i) <= 36
        TT = strvcat(TT,['1/',num2str(T(i)-24),'/2003']);
    elseif T(i) <= 48
        TT = strvcat(TT,['1/',num2str(T(i)-36),'/2004']);
    else
        TT = strvcat(TT,'1/1/2005');
    end
end
        
    
    
    