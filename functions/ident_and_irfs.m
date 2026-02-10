function [outs, vdraws, D] = ident_and_irfs( Y, X, nshocks, nimp, nvar, nAR, A0hat_dr, A_companion_dr, nbeta_dr, shocks_vec)
% IDENT_AND_IRFS Performs identification and calculates impulse response functions
%
% Inputs:
%   Y - dependent variable matrix
%   X - independent variable matrix
%   nshocks - number of shocks
%   rps - number of repetitions/draws
%   nimp - number of impulse response periods
%   nvar - number of variables
%   nAR - number of autoregressive lags
%   A0hat_dr - A0 matrix draws
%   A_companion_dr - companion form matrix draws
%   nbeta_dr - beta coefficient draws
%   shocks_vec - vector identifying which shocks to analyze
%
% Outputs:
%   outs - impulse response functions
%   vdraws - structural shock draws

% Initialize output arrays
% outs = zeros(nshocks,rps,nimp,nvar);
% vdraws = nan(length(Y),nvar,rps);
outs = zeros(nshocks,nimp,nvar);

% Process based on identification strategy
A0_temp = A0hat_dr;
[D,~] = qr(randn(nvar,nvar));
IMP_dr = A0_temp*D;
U1_dr=[IMP_dr; zeros(nvar*nAR-nvar,nvar)];
Zk1_dr = zeros(nvar,nimp,nvar*nAR);
A_temp = A0hat_dr*D;
invA_temp = A_temp\eye(size(A_temp,1));
RESID = (Y - X*nbeta_dr); % residuals
v_dr = invA_temp*RESID';
vdraws = v_dr';
impulse1_dr = zeros(nshocks,nimp,nvar);
for r=1:nshocks
    shock_id = shocks_vec(r);
    for k=1:nimp
        Zk1_dr(r,k,:)=(A_companion_dr^(k-1)*U1_dr(:,shock_id))';
    end
    impulse1_dr(r,:,1:end)=Zk1_dr(r,:,1:nvar);
    for ss=1:nvar
        outs(r,:,ss)=impulse1_dr(r,:,ss);
    end
end
end
