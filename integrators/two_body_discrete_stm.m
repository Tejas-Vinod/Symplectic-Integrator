function Phi_history = two_body_discrete_stm(method, t_vec, X, mu)
%TWO_BODY_DISCRETE_STM Tangent maps for the fixed-step two-body integrators.

arguments (Input)
    method (1,1) string
    t_vec (:,1) double {mustBeReal,mustBeFinite}
    X (:,6) double {mustBeReal,mustBeFinite}
    mu (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    Phi_history (:,:,:) double
end

Phi_history = discrete_acceleration_stm(method, t_vec, X, ...
    @(time, r) two_body_acceleration_jacobian(r, mu));
end
