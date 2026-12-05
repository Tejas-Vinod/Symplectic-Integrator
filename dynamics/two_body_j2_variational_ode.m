function dY_dt = two_body_j2_variational_ode(t, Y, mu_e)
%TWO_BODY_J2_VARIATIONAL_ODE State and STM equations with Earth's J2 perturbation.

arguments (Input)
    t (1,1) double {mustBeReal,mustBeFinite}
    Y (42,1) double {mustBeReal,mustBeFinite}
    mu_e (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    dY_dt (42,1) double
end

X = Y(1:6);
Phi = reshape(Y(7:42), 6, 6);
r = X(1:3);
G = two_body_j2_acceleration_jacobian(r, mu_e);
A = [zeros(3), eye(3); G, zeros(3)];

dX_dt = two_body_j2_ode(t, X, mu_e);
dPhi_dt = A*Phi;
dY_dt = [dX_dt; dPhi_dt(:)];
end
