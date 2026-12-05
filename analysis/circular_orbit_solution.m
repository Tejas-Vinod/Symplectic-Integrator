function X = circular_orbit_solution(t, X0, mu)
%CIRCULAR_ORBIT_SOLUTION Exact two-body solution for a circular orbit.

arguments (Input)
    t (:,1) double {mustBeReal,mustBeFinite}
    X0 (6,1) double {mustBeReal,mustBeFinite}
    mu (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
arguments (Output)
    X (:,6) double
end

r0 = X0(1:3);
v0 = X0(4:6);
r0_norm = norm(r0);
if r0_norm == 0
    error('circular_orbit_solution:InvalidInitialState', ...
        'The initial position must be nonzero.');
end

circular_speed = sqrt(mu/r0_norm);
if abs(dot(r0, v0)) > 1e-10*r0_norm*circular_speed || ...
        abs(norm(v0) - circular_speed) > 1e-10*circular_speed
    error('circular_orbit_solution:NonCircularInitialState', ...
        'The initial state must describe a circular orbit.');
end

mean_motion = sqrt(mu/r0_norm^3);
theta = mean_motion*t;
cos_theta = cos(theta);
sin_theta = sin(theta);
r = cos_theta.*r0.' + (sin_theta/mean_motion).*v0.';
v = -mean_motion*sin_theta.*r0.' + cos_theta.*v0.';
X = [r, v];
end
