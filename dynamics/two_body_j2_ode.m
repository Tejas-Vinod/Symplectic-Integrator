function dX_dt = two_body_j2_ode(t, X, mu_e)
%TWO_BODY_J2_ODE Two-body dynamics with Earth's J2 perturbation.

arguments (Input)
    t (1,1) double {mustBeReal,mustBeFinite}
    X (6,1) double {mustBeReal,mustBeFinite}
    mu_e (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    dX_dt (6,1) double
end

J2 = 1.08262668e-3;
earth_radius = 6378.1363;

r = X(1:3);
v = X(4:6);
r_norm = norm(r);
z_factor = 5*(r(3)/r_norm)^2;

a_two_body = -mu_e*r/r_norm^3;
a_j2 = 1.5*J2*mu_e*earth_radius^2/r_norm^5 * ...
    [r(1)*(z_factor - 1); ...
     r(2)*(z_factor - 1); ...
     r(3)*(z_factor - 3)];

dX_dt = [v; a_two_body + a_j2];
end
