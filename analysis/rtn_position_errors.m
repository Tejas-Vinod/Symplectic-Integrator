function [radialError, inTrackError] = rtn_position_errors(X_reference, X_numerical)
%RTN_POSITION_ERRORS Signed radial and in-track position errors in the RTN frame.

arguments (Input)
    X_reference (:,6) double {mustBeReal,mustBeFinite}
    X_numerical (:,6) double {mustBeReal,mustBeFinite}
end
arguments (Output)
    radialError (:,1) double
    inTrackError (:,1) double
end

if ~isequal(size(X_reference), size(X_numerical))
    error('rtn_position_errors:SizeMismatch', ...
        'Reference and numerical states must have the same size.');
end

r_reference = X_reference(:,1:3);
v_reference = X_reference(:,4:6);
delta_r = X_numerical(:,1:3) - r_reference;
r_norm = vecnorm(r_reference, 2, 2);
h_reference = cross(r_reference, v_reference, 2);
h_norm = vecnorm(h_reference, 2, 2);

if any(r_norm == 0) || any(h_norm == 0)
    error('rtn_position_errors:InvalidReferenceState', ...
        'Reference states must have nonzero radius and angular momentum.');
end

r_hat = r_reference ./ r_norm;
h_hat = h_reference ./ h_norm;
t_hat = cross(h_hat, r_hat, 2);

radialError = sum(delta_r .* r_hat, 2);
inTrackError = sum(delta_r .* t_hat, 2);
end
