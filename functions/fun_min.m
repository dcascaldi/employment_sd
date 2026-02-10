function x=fun_min(x,type)

if ~iscell(x)
    x(isinf(x))=NaN;
    if nargin==1; type=1; end

    J=ndims(x);                      % number of dimensions of matrix x

    if type==1; for jj=1:J; x=min(x, [], 'omitnan'); end   % take the minimum
    else
        for jj=1:J; x=max(x, [], 'omitnan'); end   % take the maximum
    end
else
    xx=x(:);
    nc=size(xx,1);

    for nn=1:nc; x=xx{nn};
        x(isinf(x))=NaN;
        if nargin==1; type=1; end

        J=ndims(x);                      % number of dimensions of matrix x

        if type==1; for jj=1:J; x=min(x, [], 'omitnan'); end   % take the minimum
        else
            for jj=1:J; x=max(x, [], 'omitnan'); end   % take the maximum
        end
        x2(nn)=x;
    end
    if type==1; x=min(x2, [], 'omitnan'); else; x=max(x2, [], 'omitnan'); end
end
end
