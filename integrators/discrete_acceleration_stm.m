function Phi_history = discrete_acceleration_stm(method, t_vec, X, jacobianAt)
%DISCRETE_ACCELERATION_STM Tangent maps for fixed-step acceleration integrators.

arguments (Input)
    method (1,1) string
    t_vec (:,1) double {mustBeReal,mustBeFinite}
    X (:,6) double {mustBeReal,mustBeFinite}
    jacobianAt (1,1) function_handle
end
arguments (Output)
    Phi_history (:,:,:) double
end

if method ~= "symplectic_euler" && method ~= "velocity_verlet"
    error('discrete_acceleration_stm:InvalidMethod', ...
        'Method must be "symplectic_euler" or "velocity_verlet".');
end
if size(X,1) ~= numel(t_vec)
    error('discrete_acceleration_stm:SizeMismatch', ...
        'There must be one state row for each time value.');
end
if any(diff(t_vec) <= 0)
    error('discrete_acceleration_stm:InvalidTimeGrid', ...
        'Time values must be strictly increasing.');
end

I = eye(3);
Phi_history = zeros(6,6,numel(t_vec));
Phi_history(:,:,1) = eye(6);

for k = 1:numel(t_vec)-1
    h = t_vec(k+1) - t_vec(k);
    r_k = X(k,1:3).';
    G_k = jacobianAt(t_vec(k), r_k);

    if method == "symplectic_euler"
        M = [I + h^2*G_k, h*I; ...
             h*G_k,       I];
    else
        r_k1 = X(k+1,1:3).';
        G_k1 = jacobianAt(t_vec(k+1), r_k1);
        R = I + 0.5*h^2*G_k;
        C = 0.5*h*(G_k + G_k1*R);
        D = I + 0.5*h^2*G_k1;
        M = [R, h*I; C, D];
    end

    Phi_history(:,:,k+1) = M*Phi_history(:,:,k);
end
end
