clear
clc

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'analysis')));
addpath(genpath(fullfile(projectRoot, 'dynamics')));
addpath(genpath(fullfile(projectRoot, 'integrators')));
outputDir = fullfile(projectRoot, 'outputs', 'figures');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

mu_e = 3.986004418e5;           % Earth's gravitational parameter, km^3/s^2
r_geo = [42164; 0; 0];           % Initial orbital radius, km

% Compute circular-orbit velocity in km/s (assuming circular prograde)
v_mag = sqrt(mu_e / norm(r_geo));
n_hat = [0; 0; 1];
r_hat = r_geo / norm(r_geo);
v_geo = v_mag * cross(n_hat, r_hat);

% Initial State
X_0 = [r_geo; v_geo];

% Simulation Time Period
T = 2 * pi * sqrt(norm(r_geo)^3 / mu_e);  % Unperturbed orbital period
number_of_orbits = 31;
tspan = [0; number_of_orbits*T];

% ode45
options = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);

%% Symplectic Euler (First-Order, Symplectic) and Velocity-Verlet (Second-Order, Symplectic)
odefun = @(t,X) two_body_j2_ode(t, X, mu_e);
dt = T/1000;                        % fixed step, s
[t_se, X_se] = symplectic_euler(odefun, tspan, X_0, dt);
[t_vv, X_vv] = velocity_verlet(odefun, tspan, X_0, dt);

if ~isequal(t_se, t_vv)
    error('main_perturbed:IntegrationGridMismatch', ...
        'The fixed-step integrators returned different time grids.');
end

%% ode45 Reference on the Fixed-Step Grid
% ode45 is an adaptive reference solver and is not generally symplectic.
[t_45, X_45] = ode45(odefun, t_se, X_0, options);
if ~isequal(t_se, t_45)
    error('main_perturbed:ReferenceGridMismatch', ...
        'ode45 did not return results on the requested comparison grid.');
end

%% Covariance Propagation
sigma_r = 1;                       % Initial position standard deviation, km
sigma_v = 1e-3;                    % Initial velocity standard deviation, km/s
P_0 = diag([sigma_r^2*ones(1,3), sigma_v^2*ones(1,3)]);

jacobianAt = @(time, position) ...
    two_body_j2_acceleration_jacobian(position, mu_e);
Phi_se = discrete_acceleration_stm( ...
    "symplectic_euler", t_se, X_se, jacobianAt);
Phi_vv = discrete_acceleration_stm( ...
    "velocity_verlet", t_vv, X_vv, jacobianAt);

Y_0 = [X_0; reshape(eye(6), 36, 1)];
[t_45_stm, Y_45_stm] = ode45( ...
    @(time, state) two_body_j2_variational_ode(time, state, mu_e), ...
    t_se, Y_0, options);
if ~isequal(t_se, t_45_stm)
    error('main_perturbed:CovarianceReferenceGridMismatch', ...
        'ode45 did not return STM results on the fixed-step output grid.');
end

Phi_45 = zeros(6,6,numel(t_45_stm));
for k = 1:numel(t_45_stm)
    Phi_45(:,:,k) = reshape(Y_45_stm(k,7:42), 6, 6);
end

[~, detP_se, detPrr_se, detP_ratio_se, detPrr_ratio_se] = ...
    covariance_from_stm(Phi_se, P_0);
[~, detP_vv, detPrr_vv, detP_ratio_vv, detPrr_ratio_vv] = ...
    covariance_from_stm(Phi_vv, P_0);
[~, detP_45, detPrr_45, detP_ratio_45, detPrr_ratio_45] = ...
    covariance_from_stm(Phi_45, P_0);

fprintf('\nJ2 covariance determinant results:\n');
fprintf('Maximum full covariance determinant ratio error:\n');
fprintf('  ode45:            %.3e\n', max(abs(detP_ratio_45 - 1)));
fprintf('  Symplectic Euler: %.3e\n', max(abs(detP_ratio_se - 1)));
fprintf('  Velocity-Verlet:  %.3e\n', max(abs(detP_ratio_vv - 1)));
fprintf('Position-only covariance determinant ratio ranges:\n');
fprintf('  ode45:            [%.6g, %.6g]\n', ...
    min(detPrr_ratio_45), max(detPrr_ratio_45));
fprintf('  Symplectic Euler: [%.6g, %.6g]\n', ...
    min(detPrr_ratio_se), max(detPrr_ratio_se));
fprintf('  Velocity-Verlet:  [%.6g, %.6g]\n', ...
    min(detPrr_ratio_vv), max(detPrr_ratio_vv));

%% Covariance Determinant Comparison
figure;
set(gcf, 'Color', 'white');

subplot(1,2,1);
semilogy(t_45_stm / T, max(abs(detP_ratio_45 - 1), eps), '--', ...
    'LineWidth', 1.5, 'DisplayName', 'ode45');
hold on;
semilogy(t_se / T, max(abs(detP_ratio_se - 1), eps), ...
    'LineWidth', 1.5, 'DisplayName', 'Symplectic Euler');
semilogy(t_vv / T, max(abs(detP_ratio_vv - 1), eps), ...
    'LineWidth', 1.5, 'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('$|\det(P)/\det(P_0)-1|$');
title('Full Phase-Space Determinant Error');
legend('Location', 'best');

subplot(1,2,2);
semilogy(t_45_stm / T, detPrr_ratio_45, '--', 'LineWidth', 1.5, ...
    'DisplayName', 'ode45');
hold on;
semilogy(t_se / T, detPrr_ratio_se, 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
semilogy(t_vv / T, detPrr_ratio_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('$\det(P_{rr})/\det(P_{rr,0})$');
title('Position-Only Covariance Determinant');
legend('Location', 'best');

sgtitle('J2 Covariance Determinants');
exportgraphics(gcf, fullfile(outputDir, 'j2_covariance_determinants.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

pos_err_se = vecnorm(X_se(:,1:3) - X_45(:,1:3), 2, 2);
pos_err_vv = vecnorm(X_vv(:,1:3) - X_45(:,1:3), 2, 2);
vel_err_se = vecnorm(X_se(:,4:6) - X_45(:,4:6), 2, 2);
vel_err_vv = vecnorm(X_vv(:,4:6) - X_45(:,4:6), 2, 2);
[radial_err_se, in_track_err_se] = rtn_position_errors(X_45, X_se);
[radial_err_vv, in_track_err_vv] = rtn_position_errors(X_45, X_vv);

fprintf('Maximum errors against ode45 (J2):\n');
fprintf('  Symplectic Euler position: %.6g km\n', max(pos_err_se));
fprintf('  Velocity-Verlet position:  %.6g km\n', max(pos_err_vv));
fprintf('  Symplectic Euler velocity: %.6g km/s\n', max(vel_err_se));
fprintf('  Velocity-Verlet velocity:  %.6g km/s\n', max(vel_err_vv));

%% Timestep Refinement and Computational Cost
steps_per_orbit = [250, 500, 1000, 2000, 4000];
dt_values = T ./ steps_per_orbit;
max_pos_err_se = zeros(size(steps_per_orbit));
max_pos_err_vv = zeros(size(steps_per_orbit));
max_vel_err_se = zeros(size(steps_per_orbit));
max_vel_err_vv = zeros(size(steps_per_orbit));
rhs_evals_se = zeros(size(steps_per_orbit));
rhs_evals_vv = zeros(size(steps_per_orbit));

baseIndex = find(steps_per_orbit == 1000, 1);
max_pos_err_se(baseIndex) = max(pos_err_se);
max_pos_err_vv(baseIndex) = max(pos_err_vv);
max_vel_err_se(baseIndex) = max(vel_err_se);
max_vel_err_vv(baseIndex) = max(vel_err_vv);
rhs_evals_se(baseIndex) = numel(t_se) - 1;
rhs_evals_vv(baseIndex) = 2*(numel(t_vv) - 1);

for refinementIndex = 1:numel(steps_per_orbit)
    if refinementIndex == baseIndex
        continue;
    end
    dt_refined = dt_values(refinementIndex);
    [t_se_refined, X_se_refined] = ...
        symplectic_euler(odefun, tspan, X_0, dt_refined);
    [t_vv_refined, X_vv_refined] = ...
        velocity_verlet(odefun, tspan, X_0, dt_refined);

    if ~isequal(t_se_refined, t_vv_refined)
        error('main_perturbed:RefinementGridMismatch', ...
            'The fixed-step integrators returned different refined grids.');
    end

    [t_45_refined, X_45_refined] = ...
        ode45(odefun, t_se_refined, X_0, options);
    if ~isequal(t_se_refined, t_45_refined)
        error('main_perturbed:RefinementReferenceGridMismatch', ...
            'ode45 did not return results on the requested refined grid.');
    end

    max_pos_err_se(refinementIndex) = max(vecnorm( ...
        X_se_refined(:,1:3) - X_45_refined(:,1:3), 2, 2));
    max_pos_err_vv(refinementIndex) = max(vecnorm( ...
        X_vv_refined(:,1:3) - X_45_refined(:,1:3), 2, 2));
    max_vel_err_se(refinementIndex) = max(vecnorm( ...
        X_se_refined(:,4:6) - X_45_refined(:,4:6), 2, 2));
    max_vel_err_vv(refinementIndex) = max(vecnorm( ...
        X_vv_refined(:,4:6) - X_45_refined(:,4:6), 2, 2));
    rhs_evals_se(refinementIndex) = numel(t_se_refined) - 1;
    rhs_evals_vv(refinementIndex) = 2*(numel(t_vv_refined) - 1);
end

fprintf('\nPerturbed convergence results over %d orbits:\n', number_of_orbits);
fprintf(['Steps/orbit  dt (s)  SE pos (km)  VV pos (km)  ' ...
    'SE vel (km/s)  VV vel (km/s)  SE RHS  VV RHS\n']);
for refinementIndex = 1:numel(steps_per_orbit)
    fprintf('%11d  %7.2f  %11.5g  %11.5g  %13.5g  %13.5g  %6d  %6d\n', ...
        steps_per_orbit(refinementIndex), dt_values(refinementIndex), ...
        max_pos_err_se(refinementIndex), max_pos_err_vv(refinementIndex), ...
        max_vel_err_se(refinementIndex), max_vel_err_vv(refinementIndex), ...
        rhs_evals_se(refinementIndex), rhs_evals_vv(refinementIndex));
end
order_pos_se = log(max_pos_err_se(1:end-1)./max_pos_err_se(2:end))/log(2);
order_pos_vv = log(max_pos_err_vv(1:end-1)./max_pos_err_vv(2:end))/log(2);
fprintf('Observed position convergence orders per dt halving:\n');
fprintf('  Symplectic Euler:');
fprintf(' %.3f', order_pos_se);
fprintf('\n  Velocity-Verlet:');
fprintf(' %.3f', order_pos_vv);
fprintf('\n');

%% Error vs RHS Evaluation Count
figure;
set(gcf, 'Color', 'white');

subplot(1,2,1);
loglog(rhs_evals_se, max_pos_err_se, '-o', 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
hold on;
loglog(rhs_evals_vv, max_pos_err_vv, '-s', 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
for refinementIndex = 1:numel(steps_per_orbit)
    text(rhs_evals_se(refinementIndex), max_pos_err_se(refinementIndex), ...
        sprintf('T/%d', steps_per_orbit(refinementIndex)));
    text(rhs_evals_vv(refinementIndex), max_pos_err_vv(refinementIndex), ...
        sprintf('T/%d', steps_per_orbit(refinementIndex)));
end
grid on;
xlabel('RHS Evaluations (labels show $\Delta t=T/N$)');
ylabel('Maximum Position Error (km)');
title('Position Error vs Computational Cost');
legend('Location', 'best');

subplot(1,2,2);
loglog(rhs_evals_se, max_vel_err_se, '-o', 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
hold on;
loglog(rhs_evals_vv, max_vel_err_vv, '-s', 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
for refinementIndex = 1:numel(steps_per_orbit)
    text(rhs_evals_se(refinementIndex), max_vel_err_se(refinementIndex), ...
        sprintf('T/%d', steps_per_orbit(refinementIndex)));
    text(rhs_evals_vv(refinementIndex), max_vel_err_vv(refinementIndex), ...
        sprintf('T/%d', steps_per_orbit(refinementIndex)));
end
grid on;
xlabel('RHS Evaluations (labels show $\Delta t=T/N$)');
ylabel('Maximum Velocity Error (km/s)');
title('Velocity Error vs Computational Cost');
legend('Location', 'best');

sgtitle('Perturbed Timestep Refinement');
exportgraphics(gcf, fullfile(outputDir, 'j2_convergence_cost.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% ECI Trajectory Comparison
figure;
set(gcf, 'Color', 'white');
set(gcf, 'Color', 'white');

% Symplectic Euler vs ode45
subplot(1,2,1);
hold on;
plot3(X_se(:,1), X_se(:,2), X_se(:,3), 'Marker', '.', ...
    'DisplayName', 'Symplectic Euler');
plot3(X_45(:,1), X_45(:,2), X_45(:,3), 'DisplayName', 'ode45');
plot3(0, 0, 0, 'ko', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'k', 'DisplayName', 'Earth Center');

grid on;
axis equal;
xlabel('x (km)');
ylabel('y (km)');
zlabel('z (km)');
title('ode45 vs Symplectic Euler');
legend('Location', 'northeast');

% Velocity-Verlet vs ode45
subplot(1,2,2);
hold on;
plot3(X_vv(:,1), X_vv(:,2), X_vv(:,3), 'Marker', '.', ...
    'DisplayName', 'Velocity-Verlet');
plot3(X_45(:,1), X_45(:,2), X_45(:,3), 'DisplayName', 'ode45');
plot3(0, 0, 0, 'ko', 'MarkerSize', 10, ...
    'MarkerFaceColor', 'k', 'DisplayName', 'Earth Center');

grid on;
axis equal;
xlabel('x (km)');
ylabel('y (km)');
zlabel('z (km)');
title('ode45 vs Velocity-Verlet');
legend('Location', 'northeast');

sgtitle('GEO Orbit with Earth J2 Perturbation');
exportgraphics(gcf, fullfile(outputDir, 'j2_trajectories.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% Position and Velocity Error
figure;
set(gcf, 'Color', 'white');
set(gca, 'Color', 'white');

subplot(1,2,1);
hold on;
plot(t_se / T, pos_err_se, 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
plot(t_se / T, pos_err_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('Position Error (km)');
title('Position Difference from ode45');
legend('Location', 'northeast');

subplot(1,2,2);
hold on;
plot(t_se / T, vel_err_se, 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
plot(t_se / T, vel_err_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('Velocity Error (km/s)');
title('Velocity Difference from ode45');
legend('Location', 'northeast');

sgtitle('Perturbed GEO Orbit: Fixed-Step Method Errors');
exportgraphics(gcf, fullfile(outputDir, 'j2_state_errors.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% Radial and In-Track Position Error
figure;
set(gcf, 'Color', 'white');

subplot(1,2,1);
hold on;
plot(t_se / T, radial_err_se, 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
plot(t_se / T, radial_err_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('Radial Position Error (km)');
title('Radial Error vs ode45');
legend('Location', 'northeast');

subplot(1,2,2);
hold on;
plot(t_se / T, in_track_err_se, 'LineWidth', 1.5, ...
    'DisplayName', 'Symplectic Euler');
plot(t_se / T, in_track_err_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('In-Track Position Error (km)');
title('In-Track Error vs ode45');
legend('Location', 'northeast');

sgtitle('Perturbed GEO Orbit: Radial and In-Track Errors');
exportgraphics(gcf, fullfile(outputDir, 'j2_rtn_position_error.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');
