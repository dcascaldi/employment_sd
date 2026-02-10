function x=fun_smooth(y,p,cut,nonan)
 
if p==1; x=y;
else
    [T, N]=size(y);
    x=NaN(T,N);
    try isnan(nonan);
        for tt=1; x(tt,:) = y(1:tt,:); end
        for tt=2:p-1; x(tt,:) = mean(y(1:tt,:)); end
        for tt=p:T; x(tt,:) = mean(y(tt-p+1:tt,:)); end
    catch
        for tt=1; x(tt,:) = y(1:tt,:); end
        for tt=2:p-1; x(tt,:) = mean(y(1:tt,:), 'omitnan'); end
        for tt=p:T; x(tt,:) = mean(y(tt-p+1:tt,:), 'omitnan'); end
    end
    try isnan(cut); x(1:p-1,:)=[]; end
end