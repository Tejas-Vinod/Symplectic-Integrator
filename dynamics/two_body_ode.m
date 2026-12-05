function dX_dt = two_body_ode(X, mu)
%TWO_BODY_ODE Computes the state derivative for the 3D two-body problem.

arguments (Input)
    X (6,1) double {mustBeReal, mustBeFinite}
    mu (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
end

arguments (Output)
    dX_dt (6,1) double
end

% Extract position and velocity vectors
r = X(1:3);
r_dot = X(4:6);

% Compute gravitational acceleration
r_ddot = -mu * r/(norm(r)^3);

% Assemble the 6x1 state derivative vector
dX_dt = [r_dot; r_ddot];
end