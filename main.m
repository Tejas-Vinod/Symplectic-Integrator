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
r_geo = [42164; 0; 0];           % Initial circular-orbit position, km

% Compute circular-orbit velocity in km/s (assuming circular prograde)
v_mag = sqrt(mu_e / norm(r_geo));
n_hat = [0; 0; 1];
r_hat = r_geo / norm(r_geo);
v_geo = v_mag * cross(n_hat, r_hat); % km/s

% Initial State
X_0 = [r_geo; v_geo];

% Simulation Time Period
T = 2 * pi * sqrt(norm(r_geo)^3 / mu_e);  % Period
number_of_orbits = 31;
tspan = [0; number_of_orbits*T];

%% Symplectic Euler (First-Order, Symplectic)
odefun = @(t,X) two_body_ode(X, mu_e);
dt = T/100;                        % symplectic step, s
[t_se, X_se] = symplectic_euler(odefun, tspan, X_0, dt);

%% Velocity-Verlet (Second-Order, Symplectic)
[t_vv, X_vv] = velocity_verlet(odefun, tspan, X_0, dt);

if ~isequal(t_se, t_vv)
    error('main:IntegrationGridMismatch', ...
        'The fixed-step integrators returned different time grids.');
end

%% Analytical Circular Orbit
X_exact = circular_orbit_solution(t_se, X_0, mu_e);
pos_err_se = vecnorm(X_se(:,1:3) - X_exact(:,1:3), 2, 2);
pos_err_vv = vecnorm(X_vv(:,1:3) - X_exact(:,1:3), 2, 2);
vel_err_se = vecnorm(X_se(:,4:6) - X_exact(:,4:6), 2, 2);
vel_err_vv = vecnorm(X_vv(:,4:6) - X_exact(:,4:6), 2, 2);
[radial_err_se, in_track_err_se] = rtn_position_errors(X_exact, X_se);
[radial_err_vv, in_track_err_vv] = rtn_position_errors(X_exact, X_vv);

fprintf('Maximum position errors against analytical orbit:\n');
fprintf('  Symplectic Euler: %.6g km\n', max(pos_err_se));
fprintf('  Velocity-Verlet:  %.6g km\n', max(pos_err_vv));
fprintf('Maximum velocity errors against analytical orbit:\n');
fprintf('  Symplectic Euler: %.6g km/s\n', max(vel_err_se));
fprintf('  Velocity-Verlet:  %.6g km/s\n', max(vel_err_vv));

%% Covariance Propagation
sigma_r = 1;                       % Initial position standard deviation, km
sigma_v = 1e-3;                    % Initial velocity standard deviation, km/s
P_0 = diag([sigma_r^2*ones(1,3), sigma_v^2*ones(1,3)]);

Phi_se = two_body_discrete_stm("symplectic_euler", t_se, X_se, mu_e);
Phi_vv = two_body_discrete_stm("velocity_verlet", t_vv, X_vv, mu_e);

Y_0 = [X_0; reshape(eye(6), 36, 1)];
options = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);
[t_45_stm, Y_45_stm] = ode45( ...
    @(t,Y) two_body_variational_ode(t, Y, mu_e), t_se, Y_0, options);
if ~isequal(t_se, t_45_stm)
    error('main:CovarianceReferenceGridMismatch', ...
        'ode45 did not return STM results on the fixed-step output grid.');
end

Phi_45 = zeros(6,6,numel(t_45_stm));
for k = 1:numel(t_45_stm)
    Phi_45(:,:,k) = reshape(Y_45_stm(k,7:42), 6, 6);
end

[P_se, detP_se, detPrr_se, detP_ratio_se, detPrr_ratio_se] = ...
    covariance_from_stm(Phi_se, P_0);
[P_vv, detP_vv, detPrr_vv, detP_ratio_vv, detPrr_ratio_vv] = ...
    covariance_from_stm(Phi_vv, P_0);
[P_45, detP_45, detPrr_45, detP_ratio_45, detPrr_ratio_45] = ...
    covariance_from_stm(Phi_45, P_0);

fprintf('\nInitial covariance standard deviations: %.3g km, %.3g km/s\n', ...
    sigma_r, sigma_v);
fprintf('Maximum full covariance determinant ratio error:\n');
fprintf('  Symplectic Euler: %.3e\n', max(abs(detP_ratio_se - 1)));
fprintf('  Velocity-Verlet:  %.3e\n', max(abs(detP_ratio_vv - 1)));
fprintf('  ode45:            %.3e\n', max(abs(detP_ratio_45 - 1)));
fprintf('Full covariance determinant, initial/final [km^6 (km/s)^6]:\n');
fprintf('  Symplectic Euler: %.12e, %.12e\n', detP_se(1), detP_se(end));
fprintf('  Velocity-Verlet:  %.12e, %.12e\n', detP_vv(1), detP_vv(end));
fprintf('  ode45:            %.12e, %.12e\n', detP_45(1), detP_45(end));
fprintf('Position-only covariance determinant, initial/final [km^6]:\n');
fprintf('  Symplectic Euler: %.12e, %.12e\n', detPrr_se(1), detPrr_se(end));
fprintf('  Velocity-Verlet:  %.12e, %.12e\n', detPrr_vv(1), detPrr_vv(end));
fprintf('  ode45:            %.12e, %.12e\n', detPrr_45(1), detPrr_45(end));
fprintf('Position-only determinant ratio ranges:\n');
fprintf('  Symplectic Euler: [%.6g, %.6g]\n', ...
    min(detPrr_ratio_se), max(detPrr_ratio_se));
fprintf('  Velocity-Verlet:  [%.6g, %.6g]\n', ...
    min(detPrr_ratio_vv), max(detPrr_ratio_vv));
fprintf('  ode45:            [%.6g, %.6g]\n', ...
    min(detPrr_ratio_45), max(detPrr_ratio_45));

%% Covariance Determinant Comparison
figure;
set(gcf, 'Color', 'white');

subplot(1,2,1);
semilogy(t_45_stm / T, max(abs(detP_ratio_45 - 1), eps), '--', ...
    'LineWidth', 1.5, 'DisplayName', 'ode45');
hold on;
semilogy(t_se / T, max(abs(detP_ratio_se - 1), eps), ...
    'LineWidth', 1.5, 'DisplayName', 'Symplectic Euler');
semilogy(t_se / T, max(abs(detP_ratio_vv - 1), eps), ...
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
semilogy(t_se / T, detPrr_ratio_vv, 'LineWidth', 1.5, ...
    'DisplayName', 'Velocity-Verlet');
grid on;
xlabel('Time (orbital periods)');
ylabel('$\det(P_{rr})/\det(P_{rr,0})$');
title('Position-Only Covariance Determinant');
legend('Location', 'best');

sgtitle('Covariance Determinants: Full vs Position-Only');
exportgraphics(gcf, fullfile(outputDir, 'unperturbed_covariance_determinants.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% Timestep Refinement and Computational Cost
steps_per_orbit = [50, 100, 200, 400, 800];
dt_values = T ./ steps_per_orbit;
max_pos_err_se = zeros(size(steps_per_orbit));
max_pos_err_vv = zeros(size(steps_per_orbit));
max_vel_err_se = zeros(size(steps_per_orbit));
max_vel_err_vv = zeros(size(steps_per_orbit));
rhs_evals_se = zeros(size(steps_per_orbit));
rhs_evals_vv = zeros(size(steps_per_orbit));

baselineIndex = find(steps_per_orbit == 100, 1);
max_pos_err_se(baselineIndex) = max(pos_err_se);
max_pos_err_vv(baselineIndex) = max(pos_err_vv);
max_vel_err_se(baselineIndex) = max(vel_err_se);
max_vel_err_vv(baselineIndex) = max(vel_err_vv);
rhs_evals_se(baselineIndex) = numel(t_se) - 1;
rhs_evals_vv(baselineIndex) = 2*(numel(t_vv) - 1);

for refinementIndex = 1:numel(steps_per_orbit)
    if refinementIndex == baselineIndex
        continue;
    end
    dt_refined = dt_values(refinementIndex);
    [t_se_refined, X_se_refined] = ...
        symplectic_euler(odefun, tspan, X_0, dt_refined);
    [t_vv_refined, X_vv_refined] = ...
        velocity_verlet(odefun, tspan, X_0, dt_refined);

    if ~isequal(t_se_refined, t_vv_refined)
        error('main:RefinementGridMismatch', ...
            'The fixed-step integrators returned different refined grids.');
    end

    X_exact_refined = circular_orbit_solution(t_se_refined, X_0, mu_e);
    max_pos_err_se(refinementIndex) = max(vecnorm( ...
        X_se_refined(:,1:3) - X_exact_refined(:,1:3), 2, 2));
    max_pos_err_vv(refinementIndex) = max(vecnorm( ...
        X_vv_refined(:,1:3) - X_exact_refined(:,1:3), 2, 2));
    max_vel_err_se(refinementIndex) = max(vecnorm( ...
        X_se_refined(:,4:6) - X_exact_refined(:,4:6), 2, 2));
    max_vel_err_vv(refinementIndex) = max(vecnorm( ...
        X_vv_refined(:,4:6) - X_exact_refined(:,4:6), 2, 2));
    rhs_evals_se(refinementIndex) = numel(t_se_refined) - 1;
    rhs_evals_vv(refinementIndex) = 2*(numel(t_vv_refined) - 1);
end

fprintf('\nUnperturbed convergence results over %d orbits:\n', number_of_orbits);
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

sgtitle('Unperturbed Timestep Refinement');
exportgraphics(gcf, fullfile(outputDir, 'unperturbed_convergence_cost.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% ECI Trajectory Comparison
figure;
set(gcf, 'Color', 'white');
set(gcf, 'Color', 'white');

% Symplectic Euler vs analytical solution
subplot(1,2,1);
hold on;
plot3(X_se(:,1), X_se(:,2), X_se(:,3), 'Marker', '.', 'DisplayName', 'Symplectic Euler');
plot3(X_exact(:,1), X_exact(:,2), X_exact(:,3), 'DisplayName', 'Analytical circular orbit');
plot3(0, 0, 0, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k', 'DisplayName', 'Earth Center');

grid on;
axis equal;
xlabel('x (km)');
ylabel('y (km)');
zlabel('z (km)');
title('Analytical Orbit vs Symplectic Euler');
legend('Location', 'northeast');

% Velocity-Verlet vs analytical solution
subplot(1,2,2);
hold on;
plot3(X_vv(:,1), X_vv(:,2), X_vv(:,3), 'Marker', '.', 'DisplayName', 'Velocity-Verlet');
plot3(X_exact(:,1), X_exact(:,2), X_exact(:,3), 'DisplayName', 'Analytical circular orbit');
plot3(0, 0, 0, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k', 'DisplayName', 'Earth Center');

grid on;
axis equal;
xlabel('x (km)');
ylabel('y (km)');
zlabel('z (km)');
title('Analytical Orbit vs Velocity-Verlet');
legend('Location', 'northeast');

sgtitle('GEO Two-Body Orbit: Numerical Method Comparison');
exportgraphics(gcf, fullfile(outputDir, 'unperturbed_trajectories.pdf'), ...
    'BackgroundColor', 'none', 'ContentType', 'vector');

%% Energy Error
relEnergy = @(X) ( ...
    0.5*vecnorm(X(:,4:6),2,2).^2 - mu_e./vecnorm(X(:,1:3),2,2) ...
    );
E_se_0 = relEnergy(X_se(1,:));
E_vv_0 = relEnergy(X_vv(1,:));

rel_err_se = abs(relEnergy(X_se) - E_se_0)./abs(E_se_0);
rel_err_vv = abs(relEnergy(X_vv) - E_vv_0)./abs(E_vv_0);
rel_err_exact = abs(relEnergy(X_exact) - E_se_0)./abs(E_se_0);

%% Relative Energy Error Comparison 
figure;
set(gcf, 'Color', 'white');
set(gca, 'Color', 'white');

% Left Plot: Symplectic Euler vs analytical solution
subplot(1,2,1);
hold on;
plot(t_se / T, rel_err_se, 'LineWidth', 1.5, 'DisplayName', 'Symplectic Euler');
plot(t_se / T, rel_err_exact, 'k--', 'LineWidth', 1.5, ...
    'DisplayName', 'Analytical circular orbit');

grid on;
xlabel('Time (orbital periods)');
ylabel('Relative Energy Error $|\Delta E / E_0|$')
title('Analytical Orbit vs Symplectic Euler');
legend('Location', 'northeast');

% Right Plot: Velocity-Verlet vs analytical solution
subplot(1,2,2);
hold on;
plot(t_vv / T, rel_err_vv, 'LineWidth', 1.5, 'DisplayName', 'Velocity-Verlet');
plot(t_se / T, rel_err_exact, 'k--', 'LineWidth', 1.5, ...
    'DisplayName', 'Analytical circular orbit');

grid on;
xlabel('Time (orbital periods)');
ylabel('Relative Energy Error $|\Delta E / E_0|$')
title('Analytical Orbit vs Velocity-Verlet');
legend('Location', 'northeast');

sgtitle('Specific Orbital Energy Conservation Error');
exportgraphics(gcf, fullfile(outputDir, 'unperturbed_energy_error.pdf'), ...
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
title('Radial Error vs Analytical Orbit');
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
title('In-Track Error vs Analytical Orbit');
legend('Location', 'northeast');

sgtitle('Radial and In-Track Position Errors');
exportgraphics(gcf, fullfile(outputDir, 'unperturbed_rtn_position_error.pdf'), ...
    'BackgroundColor', 'none', ...
    'ContentType', 'vector');