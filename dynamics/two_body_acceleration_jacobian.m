function G = two_body_acceleration_jacobian(r, mu)
%TWO_BODY_ACCELERATION_JACOBIAN Position derivative of two-body acceleration.

arguments (Input)
    r (3,1) double {mustBeReal,mustBeFinite}
    mu (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    G (3,3) double
end

r_norm = norm(r);
if r_norm == 0
    error('two_body_acceleration_jacobian:InvalidPosition', ...
        'Position must be nonzero.');
end

G = -mu*eye(3)/r_norm^3 + 3*mu*(r*r.')/r_norm^5;
end
