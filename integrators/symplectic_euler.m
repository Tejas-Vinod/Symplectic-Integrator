function [t_vec, X] = symplectic_euler(odefun, tspan, X0, dt)
%SYMPLECTIC_EULER First-order semi-implicit (symplectic) Euler integrator.
%
%   [t_vec,X] = SYMPLECTIC_EULER(odefun,tspan,X0,dt) integrates
%   dX/dt = [v; a(r)] with X=[r;v] (r,v are 3‑vectors).

%% Argument validation
arguments (Input)
    odefun (1,1) function_handle
    tspan  (2,1) double {mustBeReal,mustBeFinite}
    X0    (6,1) double {mustBeReal,mustBeFinite}
    dt    (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    t_vec (:,1) double
    X     (:,6) double
end

%% Time vector (add short final step if needed)
t0 = tspan(1); tf = tspan(2);
if tf <= t0
    error('symplectic_euler:InvalidTimeSpan', ...
        'The final time must be greater than the initial time.');
end
N_full = floor((tf-t0)/dt);               % full steps
t_vec = (0:N_full).' * dt + t0;           % regular grid
if t_vec(end) < tf                        % short last step
    t_vec = [t_vec; tf];
    N = N_full + 1;
else
    N = N_full;
end

%% State allocation
X = zeros(N+1,6);
X(1,:) = X0.';                            % row format for easy indexing

%% Symplectic‑Euler loop
for k = 1:N
    r_k = X(k,1:3).';                     % position (col)
    v_k = X(k,4:6).';                     % velocity (col)
    h = t_vec(k+1) - t_vec(k);            % actual step, including a short final step

    dXdt = odefun(t_vec(k), X(k,:).');    % [v;a] (col)
    a_k  = dXdt(4:6);                     % acceleration (km/s^2)

    v_k1 = v_k + h*a_k;                   % kick
    r_k1 = r_k + h*v_k1;                  % drift (uses new velocity)

    X(k+1,:) = [r_k1.' v_k1.'];           % store as row
end
end