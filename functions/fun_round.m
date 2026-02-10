function y=fun_round(x,jj,ndec,nint)

dd=10^ndec;
nn=nint;
if jj==0; y=nn*round(dd*fun_min(x)/nn)/dd;
elseif jj==1; y=nn*floor(dd*fun_min(x)/nn)/dd;
elseif jj==2; y=nn*ceil(dd*fun_min(x,2)/nn)/dd;
end