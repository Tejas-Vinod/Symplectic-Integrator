function dY_dt = two_body_variational_ode(t, Y, mu)
%TWO_BODY_VARIATIONAL_ODE State and STM equations for the two-body problem.

arguments (Input)
    t (1,1) double {mustBeReal,mustBeFinite}
    Y (42,1) double {mustBeReal,mustBeFinite}
    mu (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    dY_dt (42,1) double
end

X = Y(1:6);
Phi = reshape(Y(7:42), 6, 6);
r = X(1:3);
G = two_body_acceleration_jacobian(r, mu);
A = [zeros(3), eye(3); G, zeros(3)];

dX_dt = two_body_ode(X, mu);
dPhi_dt = A*Phi;
dY_dt = [dX_dt; dPhi_dt(:)];
end
