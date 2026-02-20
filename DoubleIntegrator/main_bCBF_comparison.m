%% bCBF-QP Comparison: Original vs BRS-based Backup Set
%
% Compares two bCBF-QP approaches for double integrator:
% 1. Original  2. BRS-based
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: Jungbae Chun
% Date: January 2026

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 1;               % Backup finite horizon  
params.T1 = 3;              % BRS finite horizon 
params.dt = 0.01;           % Simulation timestep
params.N_discretize = 30;   % bCBF constraint discretization
params.alpha = @(r) 15*r + r^3;           % Class K_inf function for h
params.alpha_b = @(r) 10*r;         % Class K_inf function for h_b

% SOS parameters (for BRS computation)
params.N_iter = 5;
params.deg_V = 4;
params.deg_k = 2;
params.deg_s = 2;

%% System: Double Integrator
% x_dot = [x2; u], x = [position; velocity], u in [-u_min, u_max]
% Safe set: C_S = {x : h(x) = -x1 >= 0}  

%% Step 1: Compute BRS using SOS (Algorithm 1 from Yin et al.)
fprintf('Computing BRS via SOS optimization...\n');
fprintf('(Target set = original backup set)\n\n');

[V_BRS, k_BRS_poly, gamma_BRS] = compute_BRS_SOS(params);

fprintf('  BRS computation complete.\n');
fprintf('  gamma = %.4f\n\n', gamma_BRS);

% Display k_BRS_poly
fprintf('  k_BRS_poly (full polynomial in t, x1, x2)\n');
sdisplay(k_BRS_poly);

%% Step 2: Define backup sets and controllers

% Original backup set: C_B = {x : -x1 >= 0, -x2 >= 0}
% (handled internally in simulate_bCBF_QP_orig with split constraints)

% BRS-based backup set: Omega^V_{0,gamma} 
% h_b_brs(x) = gamma - V(0,x) >= 0
h_b_BRS = @(x) gamma_BRS - evaluate_V(x, V_BRS);

% BRS-based backup controller: k(0,x)
k_b_BRS = @(x) evaluate_k(x, k_BRS_poly);

%% Step 3: Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

% Primary controller (tries to push into unsafe region)
k_p = @(x) 1;

% Simulation setup
T_sim = 10;
t_span = 0:params.dt:T_sim;

% Initial condition
x0 = [-2; 0.5];

% Simulate with original backup set
fprintf('  Simulating with original backup set...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP_orig(x0, t_span, k_p, params);

% Simulate with BRS-based backup set
fprintf('  Simulating with BRS-based backup set...\n');
[t_BRS,x_BRS,u_BRS] = simulate_bCBF_QP(x0, t_span, k_p, k_b_BRS, h_b_BRS, params);

%% Step 4: Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets C_I...\n');

x1_grid = linspace(-3, 0.5, 200);
x2_grid = linspace(-3, 3, 400);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_CI_orig(X1, X2, params);
CI_BRS = compute_CI(X1, X2, k_b_BRS, h_b_BRS, params);

% % Compute areas
% dx = (x1_grid(2)-x1_grid(1)) * (x2_grid(2)-x2_grid(1));
% area_orig = sum(CI_orig(:)) * dx;
% area_BRS = sum(CI_BRS(:)) * dx;
% 
% fprintf('  C_I area (original):  %.4f\n', area_orig);
% fprintf('  C_I area (BRS-based): %.4f\n', area_BRS);
% fprintf('  Improvement: %.2f%%\n', (area_BRS/area_orig - 1)*100);

%% Step 5: Visualization
fprintf('Plotting...\n');

figure(1);

% Original
subplot(1,2,1); hold on;
Cs_orig = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_orig = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_orig = plot([0,0], [-3,3], 'b-', 'LineWidth', 2);
Cb_orig = fill([0,-3,-3,0,0], [0,0,-3,-3,0], [0.8,0.8,1], 'FaceAlpha',0.3, 'EdgeColor','b', 'LineWidth',1.5);
[~, Ci_orig] = contour(X1, X2, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 2);
Traj_orig = plot(x_orig(:,1), x_orig(:,2), 'r-', 'LineWidth', 2);
x0_orig = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 14);
title('Original: $\mathcal{C}_B = \{-x_1 \geq 0, -x_2 \geq 0\}$', 'Interpreter', 'latex', 'FontSize', 13);
legend([Cs_orig, X_sub_Cs_orig, Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;

% BRS-based
subplot(1,2,2); hold on;
Cs_BRS = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_BRS = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_BRS = plot([0,0], [-3,3], 'b-', 'LineWidth', 2);

% Compute h_b_BRS on grid 
h_b_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        h_b_vals(i,j) = h_b_BRS([X1(i,j); X2(i,j)]);
    end
end

[~, Cb_BRS] = contourf(X1, X2, h_b_vals >= 0, [0.5, 1.5]);
set(Cb_BRS, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X2, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 2);
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,2), 'r-', 'LineWidth', 2);
x0_BRS = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 14);
title('BRS: $\mathcal{C}_B = \Omega^V_{0,\gamma}$', 'Interpreter', 'latex', 'FontSize', 13);
legend([Cs_BRS, X_sub_Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;

sgtitle(sprintf('bCBF-QP Comparison with x_0 = [-2, 0.5] and use k_{b, BRS} as k(0, x)'), 'FontSize', 14);
exportgraphics(gcf,'Original v.s. BRS.pdf')

% Control input comparison
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig, 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS, 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Control Input $u$', 'Interpreter', 'latex', 'FontSize', 14);
title('Control Input Comparison', 'FontSize', 13);
legend('Original', 'BRS', '$u_{min}$, $u_{max}$', 'Interpreter', 'latex', 'Location', 'best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf,'Control input comparison.pdf')
