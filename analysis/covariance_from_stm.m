function [P_history, fullDeterminant, positionDeterminant, ...
    fullDeterminantRatio, positionDeterminantRatio] = ...
    covariance_from_stm(Phi_history, P0)
%COVARIANCE_FROM_STM Propagate covariance and its determinant histories.

arguments (Input)
    Phi_history double {mustBeReal,mustBeFinite}
    P0 (6,6) double {mustBeReal,mustBeFinite}
end

if size(Phi_history,1) ~= 6 || size(Phi_history,2) ~= 6 || ...
        size(Phi_history,3) < 1
    error('covariance_from_stm:InvalidSTMHistory', ...
        'STM history must have size 6-by-6-by-N.');
end
if norm(P0 - P0.', 'fro') > 1e-12*norm(P0, 'fro')
    error('covariance_from_stm:NonSymmetricCovariance', ...
        'Initial covariance must be symmetric.');
end

P0 = 0.5*(P0 + P0.');
[~, p0_flag] = chol(P0);
if p0_flag ~= 0
    error('covariance_from_stm:InvalidInitialCovariance', ...
        'Initial covariance must be positive definite.');
end

numTimes = size(Phi_history,3);
P_history = zeros(6,6,numTimes);
fullDeterminant = zeros(numTimes,1);
positionDeterminant = zeros(numTimes,1);
fullDeterminantRatio = zeros(numTimes,1);
positionDeterminantRatio = zeros(numTimes,1);
logDetP0 = logDetPositiveDefinite(P0);
logDetPositionP0 = logDetPositiveDefinite(P0(1:3,1:3));

for k = 1:numTimes
    Phi = Phi_history(:,:,k);
    P = Phi*P0*Phi.';
    P = 0.5*(P + P.');
    P_history(:,:,k) = P;

    % det(P)/det(P0) = det(Phi)^2; this avoids a poorly conditioned 6x6 det.
    fullDeterminantRatio(k) = det(Phi)^2;
    fullDeterminant(k) = exp(logDetP0)*fullDeterminantRatio(k);
    logDetPosition = logDetPositiveDefinite(P(1:3,1:3));
    positionDeterminant(k) = exp(logDetPosition);
    positionDeterminantRatio(k) = exp(logDetPosition - logDetPositionP0);
end
end

function logDet = logDetPositiveDefinite(A)
[R, p] = chol(A);
if p ~= 0
    error('covariance_from_stm:CovarianceNotPositiveDefinite', ...
        'Propagated covariance must remain positive definite.');
end
logDet = 2*sum(log(diag(R)));
end
