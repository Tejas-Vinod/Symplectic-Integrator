function G = two_body_j2_acceleration_jacobian(r, mu_e)
%TWO_BODY_J2_ACCELERATION_JACOBIAN Position derivative of two-body plus J2 acceleration.

arguments (Input)
    r (3,1) double {mustBeReal,mustBeFinite}
    mu_e (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    G (3,3) double
end

r_norm = norm(r);
if r_norm == 0
    error('two_body_j2_acceleration_jacobian:InvalidPosition', ...
        'Position must be nonzero.');
end

J2 = 1.08262668e-3;
earth_radius = 6378.1363;

G_two_body = -mu_e*eye(3)/r_norm^3 + ...
    3*mu_e*(r*r.')/r_norm^5;

z = r(3);
D = diag([1, 1, 3]);
j2_scale = 1.5*J2*mu_e*earth_radius^2;
G_j2 = j2_scale * ( ...
    5*(z^2*eye(3)/r_norm^7 + 2*z*(r*[0, 0, 1])/r_norm^7 ...
        - 7*z^2*(r*r.')/r_norm^9) ...
    - D/r_norm^5 + 5*(D*r)*r.'/r_norm^7);

G = G_two_body + G_j2;
end
