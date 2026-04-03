%% bCBF-QP Comparison: Original vs BRS-based (Previous formulation)
%
% Compares two bCBF-QP approaches for double integrator:
% 1. Original: C_B = {x : -x1 - 2 - 0.5*(x2 + 1)^2 >= 0}, k_b = -1
% 2. BRS:      C_B = Omega^V_{0,gamma}, k_e(x) time-invariant
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS (Previous)\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 2;                    % Backup finite horizon  
params.T1 = 2;                   % BRS finite horizon (T = T1)
params.dt = 0.01;                % Simulation timestep
params.N_discretize = 30;        % bCBF constraint discretization
params.alpha = @(r) 15*r + r^3;  % Class K_inf function for h
params.alpha_b = @(r) 10*r;      % Class K_inf function for h_b

params.N_iter = 30;
params.deg_V = 6;
params.deg_k = 2;
params.deg_s = 2;

%% System: Double Integrator, Original backup set and controllers
h_b = @(x) -x(1) - 2 - 0.5*(x(2) + 1)^2;
k_b = @(x) -1;

%% Compute BRS using SOS (Algorithm 2)
fprintf('Computing BRS via SOS optimization...\n');

[V, k, gam] = compute_BRS_SOS(params);

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam);

display(V);
display(k);

save('BRS_SOS_result.mat', 'V', 'k', 'gam');
load('BRS_SOS_result.mat');

V_BRS = build_V_evaluator(V);
k_BRS = build_k_evaluator(k, params.u_min, params.u_max);

% BRS as a backup set
h_BRS = @(x) gam - V_BRS(x);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

k_p = @(x) 1;
T_sim = 10;
t_span = 0:params.dt:T_sim;
x0 = [-2; 0.5];

fprintf('Simulating with original backup controller...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b, h_b, params);

fprintf('Simulating with BRS-based extended backup controller...\n');
[t_BRS,x_BRS,u_BRS] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_b, k_BRS, h_b, h_BRS, params);

%% Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets C_I...\n');

x1_grid = linspace(-3, 0.5, 200);
x2_grid = linspace(-3, 3, 400);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_CI(X1, X2, k_b, h_b, params);
CI_BRS = compute_ext_CI(X1, X2, k_b, k_BRS, h_b, h_BRS, params);

%% Compute h_b and h_BRS on grid for plotting
h_b_vals = zeros(size(X1));
h_BRS_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        h_b_vals(i,j) = h_b([X1(i,j); X2(i,j)]);
        h_BRS_vals(i,j) = h_BRS([X1(i,j); X2(i,j)]);
    end
end
 
%% Visualization
fprintf('Plotting...\n');
figure(1);
 
% Original
subplot(1,2,1); hold on;
Cs_orig = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_orig = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_orig = plot([0,0], [-3,3], 'b-', 'LineWidth', 1.5);
 
[~, Cb_orig] = contourf(X1, X2, h_b_vals >= 0, [0.5,1.5]);
set(Cb_orig, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X1, X2, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_orig = plot(x_orig(:,1), x_orig(:,2), 'r-', 'LineWidth', 1.5);
x0_orig = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 10);
% title('Original: $\mathcal{C}_B = \{x : -x_1 - 2 - 0.5(x_2 + 1)^2 \geq 0\}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_orig, X_sub_Cs_orig, Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;
 
% BRS-based
subplot(1,2,2); hold on;
Cs_BRS = fill([0,-3,-3,0], [-3,-3,3,3], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_BRS = fill([0,0.5,0.5,0], [-3,-3,3,3], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_BRS = plot([0,0], [-3,3], 'b-', 'LineWidth', 1.5);
 
[~, Cb_BRS] = contourf(X1, X2, h_BRS_vals >= 0, [0.5,1.5]);
set(Cb_BRS, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X2, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,2), 'r-', 'LineWidth', 1.5);
x0_BRS = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 10);
% title('BRS: $\mathcal{C}_B = \Omega^V_{0,\gamma}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_BRS, X_sub_Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I^e$', 'Trajectory'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'FontSize', 9);
xlim([-3, 0]); ylim([-3, 3]); grid on; axis equal;
 
% sgtitle('The bCBF-QP Comparison', 'FontSize', 12);
exportgraphics(gcf, 'Original v.s. BRS.pdf');
 
% Control input comparison
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig, 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS, 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$u$', 'Interpreter', 'latex', 'FontSize', 10);
% title('Control Input Comparison', 'FontSize', 12);
legend('Original', 'BRS', '$u_{min}$, $u_{max}$', 'Interpreter', 'latex', 'Location', 'best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf, 'Control input comparison.pdf');
