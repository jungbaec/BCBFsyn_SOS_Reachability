%% bCBF-QP Comparison: Original vs BRS-based (Time-Varying)
%  Dubin's Car with Obstacle (Yin et al. 2021 Sec 5.1.1)
%
% System: x1_dot = u1, x2_dot = u2, x3_dot = x2*u1 - x1*u2
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup: k_b = sat(-x(1), -x(2)), h_b = c - x'x >= 0
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP: Dubin''s Car with Obstacle\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 2;               % Backup finite horizon  
params.T1 = 4;              % BRS finite horizon (Yin: [0, 4 sec])
params.dt = 0.01;
params.N_discretize = 40;
params.alpha = @(r) 5*r;
params.alpha_b = @(r) 3*r;
params.ode_opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% SOS parameters
params.N_iter = 5;
params.deg_V = 6;
params.deg_k = 2;
params.deg_s = 2;

% Backup set: h_b(x) = c - x'x >= 0
% c < 1.0 guarantees backup set inside safe set
params.c = 0.5^2;

% Backup controller and set, k_b(x) = sat(-x(1), -x(2)) is perfect backup controller
% controller for the set h_b(x) = c - x'*x >= 0
h_b_orig = @(x) params.c - (x(1)^2 + x(2)^2 + x(3)^2);
k_b_orig = @(x) [max(params.u_min, min(params.u_max, -x(1))); max(params.u_min, min(params.u_max, -x(2)))];

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');

[V_BRS, k1_BRS, k2_BRS, gam_BRS] = compute_BRS_SOS(params);

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam_BRS);

fprintf('V_BRS\n');
sdisplay(V_BRS);
fprintf('k1_BRS\n');
sdisplay(k1_BRS);
fprintf('k2_BRS\n');
sdisplay(k2_BRS);

save('BRS_SOS_result.mat', 'V_BRS', 'k1_BRS', 'k2_BRS', 'gam_BRS');
load('BRS_SOS_result.mat');

h_b_BRS = @(x) gam_BRS - evaluate_V(x(:), V_BRS);
k_b_BRS = @(tau, x) evaluate_TV_k(tau, x(:), k1_BRS, k2_BRS);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories...\n');

k_p = @(x) [1; -1]; 
T_sim = 10;
t_span = 0:params.dt:T_sim;
x0 = [-0.8; 1.4; 0.3];

fprintf('Simulating with original backup set...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b_orig, h_b_orig, params);

fprintf('Simulating with BRS-TV backup set...\n');
[t_BRS,x_BRS,u_BRS] = simulate_TV_bCBF_QP(x0, t_span, k_p, k_b_BRS, h_b_BRS, params);

%% Compute Controlled Invariant Sets (x1-x2 slice, x3=0)
fprintf('Computing controlled invariant sets C_I...\n');

N_grid = 100;
x1_grid = linspace(-2.5, 2.5, N_grid);
x2_grid = linspace(-2.5, 2.5, N_grid);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_CI(X1, X2, k_b_orig, h_b_orig, params);
CI_BRS  = compute_TV_CI(X1, X2, k_b_BRS, h_b_BRS, params);

%% Visualization (x1-x2 slice, x3=0)
fprintf('Plotting...\n');

% Obstacle boundary for plotting
theta_obs = linspace(0, 2*pi, 200);
obs_x1 = 1.5 + 0.5*cos(theta_obs);
obs_x2 = 0.5*sin(theta_obs);

figure(1);

% Original
subplot(1,2,1); hold on;

% Safe set is everywhere except obstacle interior => shade obstacle
fill(obs_x1, obs_x2, [1,0.9,0.9], 'EdgeColor', 'r', 'LineWidth', 1.5);

% BRS backup set
h_b_orig_vals = zeros(size(X1));
for ii = 1:size(X1,1)
    for jj = 1:size(X1,2)
        h_b_orig_vals(ii,jj) = h_b_orig([X1(ii,jj); X2(ii,jj); 0]);
    end
end
[~, Cb_orig] = contour(X1, X2, h_b_orig_vals, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X1, X2, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_orig = plot(x_orig(:,1), x_orig(:,2), 'g-', 'LineWidth', 1.5);
plot(x0(1), x0(2), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex'); ylabel('$x_2$', 'Interpreter', 'latex');
title('Original', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','southwest','FontSize',9);
xlim([-2.5,2.5]); ylim([-2.5,2.5]); grid on; axis equal;

% BRS-TV
subplot(1,2,2); hold on;

fill(obs_x1, obs_x2, [1,0.9,0.9], 'EdgeColor', 'r', 'LineWidth', 1.5);

% BRS backup set
h_b_BRS_vals = zeros(size(X1));
for ii = 1:size(X1,1)
    for jj = 1:size(X1,2)
        h_b_BRS_vals(ii,jj) = h_b_BRS([X1(ii,jj); X2(ii,jj); 0]);
    end
end
[~, Cb_BRS] = contour(X1, X2, h_b_BRS_vals, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X2, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,2), 'g-', 'LineWidth', 1.5);
plot(x0(1), x0(2), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex'); ylabel('$x_2$', 'Interpreter', 'latex');
title('BRS', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','southwest','FontSize',9);
xlim([-2.5,2.5]); ylim([-2.5,2.5]); grid on; axis equal;

sgtitle('bCBF-QP: Dubin''s Car ($x_1$-$x_2$ slice, $x_3{=}0$)', ...
    'Interpreter','latex','FontSize',12);
exportgraphics(gcf,'DubinsCar_x1x2.pdf')

%% Figure 2: Control input comparison
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig(:,1), 'b-', 'LineWidth', 1.5);
plot(t_orig(1:end-1), u_orig(:,2), 'b--', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS(:,1), 'r-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS(:,2), 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$u$', 'Interpreter', 'latex', 'FontSize', 10);
title('Control Input Comparison', 'FontSize', 12);
legend('Orig $u_1$','Orig $u_2$','BRS $u_1$','BRS $u_2$', ...
       'Interpreter','latex','Location','best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf,'DubinsCar_control.pdf')
