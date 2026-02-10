function [A_companion_dr, A0hat, nbeta_dr, sigmarep,discarded] = posterior_draws(SSE_post, v1, A_post, ixx, nvar, nAR, covid_periods, constant, test_stab)
% POSTERIOR_DRAWS Draw from the posterior distribution of VAR parameters
%
% Inputs:
%   SSE_post - posterior sum of squared errors matrix
%   v1 - degrees of freedom parameter for inverse Wishart distribution
%   A_post - posterior mean of coefficients
%   ixx - information matrix (inverse of X'X)
%   nvar - number of variables
%   nAR - number of autoregressive lags
%   covid_periods - number of COVID period dummy variables
%   constant - binary indicator for inclusion of constant term
%   test_stab - binary indicator for stability test (1 = test stability)
%
% Outputs:
%   A_companion_dr - companion form matrix
%   A0hat - structural impact matrix (Cholesky decomposition of sigmarep)
%   nbeta_dr - coefficient matrix
%   sigmarep - variance-covariance matrix

discarded = 0;
control2 = 0;

while control2 == 0
    % Draw variance-covariance matrix from inverse Wishart distribution
    sigmarep = iwishrnd(SSE_post, v1);
    
    % Draw coefficient matrix
    nbeta_dr = A_post + (chol(ixx)') * (randn((nvar*nAR+covid_periods+constant), nvar)) * (chol(sigmarep));
    
    % Compute structural impact matrix (Cholesky decomposition)
    A0hat = chol(sigmarep)';
    
    % Create companion form matrix
    A_companion_dr = zeros(nvar*nAR, nvar*nAR);
    A_companion_dr(1:nvar, :) = nbeta_dr(1:nvar*nAR, :)';
    A_companion_dr(nvar+1:nvar*nAR, 1:nvar*nAR-nvar) = eye(nvar*nAR-nvar);
    
    % Check stability if required
    if test_stab == 1
        EI_a = eig(A_companion_dr); 
        ROOTS_a = abs(EI_a); 
        ROOTS_a = sortrows(ROOTS_a, 1);
        eigAR_a = ROOTS_a(nAR*nvar, :);
        
        if eigAR_a < 1.01 % Check stability condition
            control2 = 1;
        else
            discarded = discarded + 1;
            continue
        end
    else
        control2 = 1;
    end
end
end