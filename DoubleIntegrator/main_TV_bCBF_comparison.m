%% bCBF-QP Comparison: Original vs BRS-based (Time-Varying)
%
% Compares two bCBF-QP approaches for double integrator:
% 1. Original: C_B = {x : -x1 - 2 - 0.5*(x2 + 1)^2 >= 0}, k_b = -1
% 2. BRS-TV:   C_B = Omega^V_{0,gamma}, k_b = k(tau,x) (time-varying)
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS-TV\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 2;               % Backup finite horizon  
params.T1 = 3;              % BRS finite horizon 
params.dt = 0.01;           % Simulation timestep
params.N_discretize = 30;   % bCBF constraint discretization
params.alpha = @(r) 15*r + r^3;           % Class K_inf function for h
params.alpha_b = @(r) 10*r;               % Class K_inf function for h_b

% SOS parameters (for BRS computation)
params.N_iter = 10;
params.deg_V = 6; 
params.deg_k = 2;
params.deg_s = 2;

%% System: Double Integrator, Original backup set and controllers
% x_dot = [x2; u], x = [position; velocity], u in [-u_min, u_max]
% Safe set: C_S = {x : h(x) = -x1 >= 0}  
% Original backup set: C_B = {x : -x1 - 2 - 0.5*(x2 + 1)^2 >= 0}
% Original backup controller: k_b = -1
h_b_orig = @(x) -x(1) - 2 - 0.5*(x(2) + 1)^2;
k_b_orig = @(x) -1;

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');
fprintf('(Target set = original backup set)\n\n');

[V_BRS, k_BRS, gam_BRS] = compute_BRS_SOS(params);

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam_BRS);

% Display V_BRS and k_BRS
fprintf('V_BRS\n');
sdisplay(V_BRS);
fprintf('k_BRS\n');
sdisplay(k_BRS);

% BRS-based backup set: Omega^V_{0,gamma}
% h_b_BRS(x) = gamma - V(0,x) >= 0
h_b_BRS = @(x) gam_BRS - evaluate_V(x, V_BRS);

% BRS-based backup controller: k(tau, x)
k_b_BRS = @(tau, x) evaluate_TV_k(tau, x, k_BRS);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

% Primary controller (tries to push into unsafe region)
k_p = @(x) 1;

% Simulation setup
T_sim = 10;
t_span = 0:params.dt:T_sim;

% Initial condition
x0 = [-2; 0.5];

% Simulate with original backup set
fprintf('Simulating with original backup set...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b_orig, h_b_orig, params);

% Simulate with BRS-based backup set (time-varying controller)
fprintf('Simulating with BRS-TV backup set...\n');
[t_BRS,x_BRS,u_BRS] = simulate_TV_bCBF_QP(x0, t_span, k_p, k_b_BRS, h_b_BRS, params);

%% Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets C_I...\n');

x1_grid = linspace(-3, 0.5, 200);
x2_grid = linspace(-3, 3, 400);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_CI(X1, X2, k_b_orig, h_b_orig, params);
CI_BRS = compute_TV_CI(X1, X2, k_b_BRS, h_b_BRS, params);

%% Visualization
fprintf('Plotting...\n');
figure(1);

% Original
subplot(1,2,1); hold on;
Cs_orig = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_orig = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_orig = plot([0,0], [-3,3], 'b-', 'LineWidth', 1.5);

% Compute h_b_orig on grid
h_b_orig_vals = zeros(size(X1));
for ii = 1:size(X1,1)
    for jj = 1:size(X1,2)
        h_b_orig_vals(ii,jj) = h_b_orig([X1(ii,jj); X2(ii,jj)]);
    end
end
[~, Cb_orig] = contourf(X1, X2, h_b_orig_vals >= 0, [0.5,1.5]);
set(Cb_orig, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X1, X2, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_orig = plot(x_orig(:,1), x_orig(:,2), 'r-', 'LineWidth', 1.5);
x0_orig = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 10);
title('Original: $\mathcal{C}_B = \{x : -x_1 - 2 - 0.5(x_2 + 1)^2 \geq 0\}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_orig, X_sub_Cs_orig, Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;

% BRS-TV
subplot(1,2,2); hold on;
Cs_BRS = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_BRS = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_BRS = plot([0,0], [-3,3], 'b-', 'LineWidth', 1.5);

% Compute h_b_BRS on grid 
h_b_BRS_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        h_b_BRS_vals(i,j) = h_b_BRS([X1(i,j); X2(i,j)]);
    end
end
[~, Cb_BRS] = contourf(X1, X2, h_b_BRS_vals >= 0, [0.5,1.5]);
set(Cb_BRS, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X2, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,2), 'r-', 'LineWidth', 1.5);
x0_BRS = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 10);
title('BRS: $\mathcal{C}_B = \Omega^V_{0,\gamma}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_BRS, X_sub_Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;

sgtitle('The bCBF-QP Comparison with x_0 = [-2, 0.5]', 'FontSize', 12);
exportgraphics(gcf,'Original v.s. BRS-TV.pdf')

% Control input comparison
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig, 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS, 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$u$', 'Interpreter', 'latex', 'FontSize', 10);
title('Control Input Comparison', 'FontSize', 12);
legend('Original', 'BRS', '$u_{min}$, $u_{max}$', 'Interpreter', 'latex', 'Location', 'best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf,'Control input comparison TV.pdf')
