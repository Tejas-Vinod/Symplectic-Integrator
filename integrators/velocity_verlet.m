function [t_vec, X] = velocity_verlet(odefun, tspan, X0, dt)
%VELOCITY_VERLET Second-order symplectic (Störmer-Verlet) integrator.
%
%   [t,X] = VELOCITY_VERLET(odefun,tspan,X0,dt) integrates a
%   second‑order system   dX/dt = [v; a(r)]
%   with state X = [r; v] (r,v are 3‑vectors).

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
    error('velocity_verlet:InvalidTimeSpan', ...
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

%% Velocity‑Verlet loop
for k = 1:N
    r_k = X(k,1:3).';                     % position (col)
    v_k = X(k,4:6).';                     % velocity (col)

    dXdt = odefun(t_vec(k), X(k,:).');    % [v;a] (col)
    a_k  = dXdt(4:6);                     % acceleration (km/s^2)

    h = t_vec(k+1) - t_vec(k);             % actual step, including a short final step
    
    % Position update (full step with half‑kick)
    r_k1 = r_k + v_k*h + 0.5*a_k*h^2;
    
    % Acceleration at the new position
    dXdt_new = odefun(t_vec(k+1), [r_k1; v_k]); % v not needed, only a
    a_k1 = dXdt_new(4:6);
    
    % Velocity update (average of old & new acceleration)
    v_k1 = v_k + 0.5*(a_k + a_k1)*h;
    
    % Store
    X(k+1,:) = [r_k1.' v_k1.'];
end
end